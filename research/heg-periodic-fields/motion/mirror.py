# SPDX-License-Identifier: Apache-2.0
"""Post-hoc signed mirror of the frozen transfer direction. No new sampling."""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import time

import numpy as np

import stats31 as st
import transfer_motion as tm
from uncertainty import _check_disjoint


CELLS = tm.TARGETS + [tm.SOURCE]
WORK = Path("work/motion")
FREEZE = tm.OUT/"mirrorFrozenR0.json"
SCORE = tm.OUT/"mirrorR0R1.json"
LAWS = ("primary", "bounded")
LEVELS = ("D", "Transfer", "Minus", "Quarter")
DIFF = {
    "TransferGain": {"D": 1., "Transfer": -1.},
    "minusGain": {"D": 1., "Minus": -1.},
    "quarterGain": {"D": 1., "Quarter": -1.},
    "odd": {"Transfer": .5, "Minus": -.5},
    "even": {"Transfer": .5, "Minus": .5, "D": -1.},
}
PREDICT = ("slope", "quadratic", "metric", "taylorGain", "mirrorGain")
FIELDS = (*LEVELS, *DIFF)
WARNING = ("Post-hoc on archived Refit chains. Conventional 64/30 R1 crystal twist 11 "
           "failed overlap. Bounded shifts reuse the same configurations. "
           "Uncertainties condition on the fitted models and fixed transfer law.")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def publish(path, obj):
    raw = (json.dumps(obj, separators=(",", ":"), allow_nan=False,
                      default=lambda x: x.tolist())+"\n").encode()
    if path.exists():
        if path.read_bytes() != raw:
            raise ValueError(f"Different existing result at {path}")
    else:
        tm.exclusive(path, raw)


def corrections(x, basis, deltas, K):
    """Two basis calls per chain yield all four states and analytic derivatives."""
    out = []
    for chain in x:
        d, t = [basis.ev(chain, deltas[k]) for k in ("D", "Transfer")]
        u = t-d
        def dot(a, b):
            return K*np.einsum("ij,ij->i", a[:, 2:], b[:, 2:])
        out.append(np.stack([d[:, 0], t[:, 0], dot(d, d), dot(t, t),
                             2*dot(d, u), dot(u, u)]))
    a, b, h, h1, l, q = np.stack(out, axis=1)
    np.testing.assert_allclose(h+l+q, h1, atol=1.e-10, rtol=1.e-11)
    u = b-a
    levels = dict(D=(a, h), Transfer=(b, h1), Minus=(a-u, h-l+q),
                  Quarter=(a+.25*u, h+.25*l+.0625*q))
    return levels, u, l, q


def analytic(h, u, l, q, w):
    """Taylor series of the signed ratio about D, through the t^2 coefficient."""
    assert w.sum() > 0
    x = 2*(u-u.mean())
    h = h-(h*w).sum()/w.sum()
    # Coefficients of denominator and centered numerator after exp(t*x).
    half = .5*x*x
    b, c = l+x*h, q+x*l+half*h
    rows = np.stack([w, w*x, w*half, w*h, w*b, w*c], axis=-1)
    full = rows.sum(axis=(0, 1))
    _, d1, d2, e, n1, _ = full/full[0]
    # Influence functions up to an additive constant in each ratio observable.
    dy = b-d1*h-e*x
    dz = c-d1*dy-(n1-d1*e)*x-d2*h-e*half
    scores = st.summarize(
        {k: st.ratio_rows(y, w) for k, y in (("slope", dy), ("quadratic", dz))},
        dict(slope={"slope": 1}, quadratic={"quadratic": 1},
             taylorGain={"slope": -.25, "quadratic": -.0625}))["stats"]

    def exact(sums):
        assert np.all(sums[..., 0] > 0)
        z = sums[..., 1:]/sums[..., :1]
        v, a, y, f, g = np.moveaxis(z, -1, 0)
        first = f-v*y
        second = g-v*first-a*y
        return np.stack([first, second, -.25*first-.0625*second], axis=-1)

    def jack(bank):
        per = bank.sum(1)
        total = per.sum(0)
        return exact(total), exact(total-per)

    def err(leave):
        return np.sqrt(len(leave)-1)*leave.std(axis=0)

    point, leave = jack(rows)
    a, la = jack(rows[::2])
    b, lb = jack(rows[1::2])
    mid = h.shape[1]//2
    c, lc = jack(rows[:, :mid])
    d, ld = jack(rows[:, mid:])
    # Replace linearized point estimates and jackknives. Retain influence blocks,
    # tails and lag diagnostics of the exact derivatives at the full moments.
    for k, pair in dict(value=(point, err(leave)), start=(a-b, np.hypot(err(la), err(lb))),
                        time=(c-d, err(lc-ld))).items():
        for name, z in zip(("slope", "quadratic", "taylorGain"), np.array(pair).T):
            scores[name][k] = z
    return scores


def estimator(y, corr, old, prefix, predict):
    levels, u, l, q = corr
    items, overlap = {}, {}
    for name, (log, cost) in levels.items():
        rw = np.exp(2*(log-log.max()))
        items[name] = st.ratio_rows(y[:, :, 1]+cost, y[:, :, 0]*rw)
        overlap[name] = dict(essFraction=rw.mean()**2/np.mean(rw**2),
                             maxRelative=rw.max()/rw.mean(), logRange=[log.min(), log.max()])
    forms = {name: {name: 1.} for name in LEVELS}
    forms.update(DIFF)
    if predict:
        items["metric"] = st.ratio_rows(q, items["D"][:, :, 1])
        forms.update(metric={"metric": 1.},
                     mirrorGain={"D": .0625, "Transfer": -.15625, "Minus": .09375})
    z = st.summarize(items, forms)
    stats = z["stats"]
    if predict:
        stats.update(analytic(y[:, :, 1]+levels["D"][1], u, l, q, items["D"][:, :, 1]))
    # Same chains, same normalization and same terms as the original transfer.
    for name in ("D", "Transfer"):
        j = old["names"].index(prefix+name)
        np.testing.assert_allclose(z["sums"][:, z["names"].index(name)],
                                   np.asarray(old["sums"])[:, j], rtol=2.e-10, atol=1.e-6)
    worst = 0.
    for name in ("D", "Transfer", "TransferGain"):
        a, b = stats[name], old["stats"][prefix+name]
        for field in ("value", "start", "time"):
            np.testing.assert_allclose(a[field], b[field], atol=1.e-6, rtol=0)
        for length, val in b["blocks"].items():
            np.testing.assert_allclose(a["blocks"][length], val, atol=1.e-6, rtol=0)
        worst = max(worst, np.max(abs(np.subtract(a["value"], b["value"]))))
    return dict(stats=stats, weights={k: z["weights"][k] for k in LEVELS},
                overlap=overlap, maxTransferError=worst)


def run_job(n, r, p, stage, t, basis, names, used, paths, reference):
    k, d, x, rows, motion, seeds = tm.load(p, n, r, stage, t, names, used, paths)
    old = reference["estimates"][k]
    assert seeds == old["streams"] and motion["chainIDs"] == old["motion"]["chainIDs"]
    wr = tm.data(names["Refit"])["w"]
    delta = {j: np.subtract(tm.data(names[j])["w"], wr) for j in ("D", "Transfer")}
    if (n, r) == tm.SOURCE:
        np.testing.assert_allclose(delta["Transfer"], 0., atol=1.e-12)
    point = tm.point_check(d, names, basis, delta, x, rows[""])
    corr = corrections(x, basis, delta, 5.e5/(n*r*r))
    tests = {pre or "primary": estimator(y, corr, old, pre, stage == "R0")
             for pre, y in rows.items()}
    print(k, "odd and even energy cost", *(tests["primary"]["stats"][field]["value"]
                                           for field in ("odd", "even")), flush=True)
    return dict(key=k, motion=motion, streams=seeds, tests=tests, point=point)


def name(cell):
    return f"{cell[0]}r{cell[1]}"


def stage_cache(cell, stage):
    return WORK/f"mirror{name(cell)}{stage}.json"


def prepare(cells, stage):
    code = {str(k): sha(k) for k in map(Path, (__file__, tm.__file__, st.__file__,
                                                  "grid/uncertainty.py", "day/densities.py",
                                                  "work/day/density.so"))}
    for n, r in cells:
        start = time.monotonic()
        file = stage_cache((n, r), stage)
        refpath = tm.OUT/f"transfer{n}r{r}R0R1.json"
        ref = json.loads(refpath.read_bytes())
        assert ref["stages"] == ["R0", "R1"] and (ref["n"], ref["rs"]) == (n, r)
        tag = dict(stage=stage, n=n, rs=r, code=code, reference=sha(refpath))
        names, used, paths = {}, set(), set()
        for p in "GC":
            fits, forbidden, train = tm.models(p, n, r)
            assert ref["models"][p] == {a: dict(fit=k, sha256=tm.digest(k))
                                        for a, k in fits.items()}
            names[p] = fits
            used.update(forbidden)
            paths.update(train)
        if file.exists():
            if json.loads(file.read_bytes())["tag"] != tag:
                raise ValueError(f"Stale cache {file}")
            continue
        basis = tm.Basis(n, mesh=n, cut=1.3)
        assert all(tm.data(k)["names"] == basis.names for d in names.values() for k in d.values())
        records = [run_job(n, r, p, stage, t, basis, names[p], used, paths, ref)
                   for p in "GC" for t in (0, 1)]
        publish(file, dict(tag=tag, jobs=records, seconds=time.monotonic()-start,
                           peakKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
        print("cached", file, flush=True)


def average(parts):
    return st.combine([(1./len(parts), s) for s in parts])


def diagnostics(rows):
    w = [z for row in rows for z in row["weights"].values()]
    return dict(minSignedESS=min(z["ESS"] for z in w), minDelete=min(z["minDelete"] for z in w),
                minSign=min(z["sign"] for z in w),
                maxRelative=max(z["maxRelative"] for z in w),
                minAmplitudeESS=min(z["essFraction"] for row in rows for z in row["overlap"].values()),
                maxTransferError=max(row["maxTransferError"] for row in rows))


def reduce_jobs(by_stage, score, pred):
    def avg(stage, k):
        return average([row["stats"][k] for row in by_stage[stage]])
    if not score:
        return {k: avg("R0", k) for k in PREDICT}
    result = {k: average([avg(i, k) for i in ("R0", "R1")]) for k in FIELDS}
    result.update(pred)
    actual = result["R1quarterGain"] = avg("R1", "quarterGain")
    for key in ("taylorGain", "mirrorGain"):
        result["R1minus"+key[0].upper()+key[1:]] = st.combine([(1., actual), (-1., pred[key])])
    return result


def compact(fields):
    return {k: dict(value=a["value"], blocks=a["blocks"], maxBlockSE=a["maxBlockSE"])
            for k, a in fields.items()}


def summary(score):
    stages = ("R0", "R1") if score else ("R0",)
    frozen = json.loads(FREEZE.read_bytes()) if score else None
    files = [stage_cache(c, s) for c in CELLS for s in stages]
    banks = [json.loads(f.read_bytes()) for f in files]
    jobs = [x for bank in banks for x in bank["jobs"]]
    _check_disjoint(jobs)
    lookup = {x["key"]: x["tests"] for x in jobs}
    data = dict(warning=WARNING, source=name(tm.SOURCE),
                inputs={f.name: sha(f) for f in files}, cells={}, targets={},
                seconds=sum(b["seconds"] for b in banks), peakKiB=max(b["peakKiB"] for b in banks))
    if score:
        assert all(data["inputs"][k] == h for k, h in frozen["inputs"].items())
        data["frozenSHA256"] = sha(FREEZE)
    for cell in CELLS:
        label = name(cell)
        arms = data["cells"][label] = {}
        for estimator in LAWS:
            arms[estimator] = {}
            for p in "GC":
                law = estimator if p == "C" else "primary"
                rows = {s: [lookup[tm.key(p, *cell, s, t)][law] for t in (0, 1)] for s in stages}
                pred = frozen["cells"][label][estimator][p]["stats"] if score else None
                stats = reduce_jobs(rows, score, pred)
                # Preserve full R0 prediction diagnostics for independent R1 subtraction.
                arm = dict(stats=compact(stats) if score else stats,
                           weights=diagnostics([v for group in rows.values() for v in group]))
                arms[estimator][p] = arm
    if score:
        for group in ("64", "128", "seven"):
            chosen = [name(c) for c in tm.TARGETS if group in ("seven", str(c[0]))]
            target = data["targets"][group] = {}
            for est in LAWS:
                target[est] = {}
                for p in "GC":
                    arms = [data["cells"][c][est][p] for c in chosen]
                    fields = {}
                    for k in arms[0]["stats"]:
                        values = [x["stats"][k] for x in arms]
                        lengths = set.intersection(*(set(a["blocks"]) for a in values))
                        blocks = {b: np.linalg.norm([a["blocks"][b] for a in values])/len(values)
                                  for b in sorted(lengths, key=int)}
                        point, err = np.array([a["value"] for a in values]).T
                        fields[k] = dict(value=[point.mean(), np.linalg.norm(err)/len(err)],
                                         blocks=blocks, maxBlockSE=max(blocks.values()),
                                         positive=int((point>0).sum()))
                    weight = {k: (min if k.startswith("min") else max)(x["weights"][k] for x in arms)
                              for k in arms[0]["weights"]}
                    target[est][p] = dict(count=len(chosen), stats=fields, weights=weight)
                    print(group, est, p, " ".join(f"{k}={x['value'][0]:+.5f}±{x['value'][1]:.5f}"
                        for k, x in fields.items() if k in ("TransferGain", "odd", "even",
                        "taylorGain", "R1quarterGain", "R1minusTaylorGain")), flush=True)
    publish(SCORE if score else FREEZE, data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["freeze", "score", "all"])
    parser.add_argument("--cell", nargs=2, type=int, metavar=("N", "RS"), help="cache one cell only")
    opt = parser.parse_args()
    if not __debug__:
        parser.error("Enable Python assertions")
    cells = CELLS if opt.cell is None else [tuple(opt.cell)]
    if cells[0] not in CELLS or (opt.cell and opt.action == "all"):
        parser.error("Use freeze or score with one valid cell")
    WORK.mkdir(exist_ok=True, parents=True)
    print(WARNING, flush=True)
    if opt.action in ("freeze", "all"):
        prepare(cells, "R0")
        if not opt.cell:
            summary(False)
    if opt.action in ("score", "all"):
        if not FREEZE.exists():
            raise FileNotFoundError("Run freeze over all eight cells first")
        if opt.action != "all":
            prepare(CELLS, "R0")
            summary(False)
        prepare(cells, "R1")
        if not opt.cell:
            summary(True)


if __name__ == "__main__":
    main()
