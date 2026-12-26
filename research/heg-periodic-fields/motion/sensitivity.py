"""Post-hoc checks for the frozen Cross campaign. Run from the research root."""
import argparse
import json
from pathlib import Path

import numpy as np
from stats31 import combine, pool

DATA = Path("motion/data")
SOURCE = "gap128r31X0X1X2X3X4X5"
FIELDS = ("E", "bounded", "Bragg", "pinReg", "B", "boundedB", "T", "V")
MALA = {"X2", "X5"}
HALVES = {"start": ("even", "odd"), "steps": (".112", ".143"), "time": ("early", "late")}


def load(name):
    return json.loads((DATA / (name + ".json")).read_text())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check(x, y):
    np.testing.assert_allclose(x, y, rtol=2.e-12, atol=2.e-8, equal_nan=False)


def ratios(z):
    require(np.isfinite(z).all() and (z[..., 1] > 0).all(), "invalid signed mass")
    return z[..., 0] / z[..., 1]


def covariance(leave):
    x = leave - leave.mean(axis=0)
    return ((len(x)-1)/len(x)) * (x.T @ x)


def jack(sums):
    total = sums.sum(0)
    leave = ratios(total - sums)
    return ratios(total), covariance(leave), leave


def errors(cov):
    return np.sqrt(cov.diagonal())


def totals(rec, fields=FIELDS):
    # The fluid has exactly the same observations for E and bounded.
    names = rec["names"]
    return np.asarray(rec["sums"])[:, [names.index(f if f in names else
                      {"bounded": "E", "boundedB": "B"}[f]) for f in fields]]


def records(source):
    jobs, covs = {}, {}
    for j in range(6):
        for p in "GC":
            for t in (0, 1):
                stage = f"X{j}"
                key = f"mx{p}128r31{stage}1{t}"
                rec = load("stats_" + key)
                cfg = load(key)
                c = cfg["cfg"]
                require(key == rec["key"] == c["name"] and cfg["status"] == "complete"
                        and rec["model"] == c["fit"] == "guide31" + p + "Cross"
                        and rec["modelSHA256"] == c["sha"]
                        and (c["n"], c["rs"], c["tw"]) == (128, 31, t)
                        and rec["chains"] == c["chains"] == 12
                        and rec["count"] == c["count"] == 8192
                        and (c["step"] == [.112, .143] if stage in MALA
                             else c["jitter"] == .19 and not isinstance(c["step"], list)),
                        "wrong job " + key)
                theta, cov, _ = jack(totals(rec))
                check([rec["stats"][f]["value"] for f in FIELDS], np.stack([theta, errors(cov)], 1))
                jobs[stage, p, t], covs[stage, p, t] = rec, cov
    require(source["jobs"] == [r["key"] for r in jobs.values()], "wrong source order")
    for p in "GC":
        require(len({r["modelSHA256"] for (_, q, _), r in jobs.items() if q == p}) == 1,
                "mixed fits")
    for group in ([s for r in jobs.values() for s in r["streams"]],
                  [h for r in jobs.values() for h in r["motion"]["chainIDs"]]):
        require(len(set(group)) == len(group), "shared streams or paths")
    return jobs, covs


def span(x):
    a = list(x)
    return [min(a), max(a)]


def diagnostics(recs):
    # Ranges refer to jobs, including all tails. Influence variance is on a
    # single draw, before any autocorrelation or chain averaging.
    out = dict(jobs=len(recs), draws=sum(r["count"]*r["chains"] for r in recs),
               seconds=sum(r["seconds"] for r in recs), peakKiB=max(r["peakKiB"] for r in recs),
               postSeconds=sum(r["postSeconds"] for r in recs),
               postPeakKiB=max(r["postPeakKiB"] for r in recs),
               minMotion=min(r["motion"]["minFrequency"] for r in recs),
               longestHold=max(max(r["motion"]["longestHolds"]) for r in recs),
               weights={}, influence={})
    for k in (["E", "bounded"] if "bounded" in recs[0]["weights"] else ["E"]):
        w = [r["weights"][k] for r in recs]
        out["weights"][k] = {f: span(x[f] for x in w)
                             for f in ("ESS", "maxRelative", "maxAbs", "sign", "minDelete")}
    for k in FIELDS[:6]:
        a = [r["stats"][k] for r in recs]
        out["influence"][k] = dict(tau=span(s["tau"] for s in a),
            variance=span(s["influenceVariance"] for s in a),
            maxAbsQuantiles=np.max([s["influenceQuantiles"] for s in a], axis=0),
            ESSperSecond=span(s["ESSperSecond"] for s in a),
            lagLimits=sum(s["lagLimit"] for s in a))
    return out


def joint(cov, diff):
    # Columns 0 and 1 are the usual and bounded projections of one contrast.
    return dict(boundedMinusE=[diff, np.sqrt(max(0., cov[0,0]+cov[1,1]-2*cov[0,1]))],
                correlation=cov[0,1]/np.sqrt(cov[0,0]*cov[1,1]))


def panel(jobs, covs):
    z = pool(jobs, FIELDS[:6])
    out = {}
    for label, report in [("all", z["all"]), *z["twists"].items()]:
        sub = {i: r for i, r in jobs.items() if label == "all" or str(i[2]+10) == label}
        mass = 2/len(sub)
        # The two arms are independent, while metrics within each arm share chains.
        cov = sum(covs[i] for i in sub)*mass**2
        view = {f: {k: a["value"] for k, a in r.items()} for f, r in report.items()}
        check(errors(cov)[:6], [view[f]["gap"][1] for f in FIELDS[:6]])
        view.update(joint(cov, view["bounded"]["gap"][0]-view["E"]["gap"][0]))
        if label == "all":
            view["gapCovariance"] = cov
            view["details"] = {f: report[f]["gap"] for f in ("E", "bounded", "Bragg")}
            view["pinRegDetails"] = {p: report["pinReg"][p] for p in "GC"}
            view["diagnostics"] = {p: diagnostics([r for (_, q, _), r in sub.items() if q == p])
                                   for p in "GC"}
        out[label] = view
    return out


def method_difference(jobs):
    # Each sampler is separately normalized. The independent groups are sized
    # 4 and 2 batches, respectively. Include both twists before differencing.
    out = {}
    for label in ("all", "10", "11"):
        parts = {}
        for k in FIELDS[:6]:
            arms = {}
            for p in "GC":
                rows = [(b, r["stats"][k]) for (b, q, t), r in jobs.items()
                        if q == p and (label == "all" or str(10+t) == label)]
                div = 2 if label == "all" else 1
                arms[p] = [((-1/2 if b in MALA else 1/4)/div, r) for b, r in rows]
            gap = combine(arms["G"] + [(-a, r) for a, r in arms["C"]])
            parts[k] = dict(G=combine(arms["G"])["value"], C=combine(arms["C"])["value"],
                            gap=gap["value"], lagSE=gap["lagSE"], maxBlockSE=gap["maxBlockSE"])
        out[label] = parts
    return out


def first_period(rec):
    # stats_ stores time differences but no signed masses for the two periods.
    # Read only rows, never x. A small cache makes exact compact replay possible.
    key = rec["key"]

    def bank(path):
        with np.load(path, allow_pickle=False) as z:
            y = z["rows"]
        require(y.shape == (12,8192,8) and y.dtype == np.float64
                and np.isfinite(y).all(), str(path))
        return y

    y = bank(Path("work/day", key + ".npz"))
    if "bounded" in rec["names"]:
        z = bank(Path("work/grid", "shift" + key + ".npz"))
        np.testing.assert_array_equal(y[:,:,4:], z[:,:,4:])
    else:
        require((y[:,:,0] == 1).all(), "fluid weight")
        z = y
    data = []
    for a in (y, z):
        w = a[:,:,0]
        data.append(np.stack([w*a[:,:,1], w], -1))
    pairs = np.stack(data, 2)
    check(pairs.sum(1), totals(rec, FIELDS[:2]))
    return pairs[:, :4096].sum(1)


def split(rec, axis, cache, replay):
    full = totals(rec, FIELDS[:2])
    key = rec["key"]
    if axis == "time":
        early = np.asarray(replay[key]) if replay is not None else first_period(rec)
        require(early.shape == full.shape, "time cache " + key)
        cache[key] = early
        sides = (early, full - early)
    else:
        j = np.arange(len(full))
        left = (j % 2 == 0) if axis == "start" else (j % 4 < 2)
        sides = (full[left], full[~left])
    a, b = [jack(s) for s in sides]
    check(ratios(sum(s.sum(0) for s in sides)), jack(full)[0])
    contrast = a[0]-b[0]
    se = errors(covariance(a[2]-b[2]) if axis == "time" else a[1]+b[1])
    check(np.stack([contrast, se], 1), [rec["stats"][f][axis] for f in FIELDS[:2]])
    return {label: (x, c) for label, (x, c, _) in zip(HALVES[axis], (a, b))}


def stress(jobs, covs, source, replay):
    cache, cases, extrema = {}, [], {}
    allgap = source["all"]
    base = np.array([allgap[k]["gap"]["value"][0] for k in FIELDS[:2]])
    mass = 2 / len(jobs)
    pooled = sum(cov[:2, :2] for cov in covs.values()) * mass**2
    check(errors(pooled), [allgap[k]["gap"]["value"][1] for k in FIELDS[:2]])
    for flag in source["flags"]:
        stage, p, t, field, test, value, error = flag
        idx = stage, p, t
        r = jobs[idx]
        check(r["stats"][field][test], [value, error])
        require(abs(value) >= 3*error, "flag threshold")
        # Whole-job B flags identify no suspect half. For those jobs show
        # all available split axes, without inferring the source of the flag.
        axes = [test]
        if test == "value":
            require(field == "B" and p == "G", "unexpected value warning")
            axes = ["start", "time"] + (["steps"] if stage in MALA else [])
        rec = dict(key=r["key"], field=field, test=test, observed=[value, error], splits={})
        for axis in axes:
            sides = split(r, axis, cache, replay)
            choices = {}
            for label, (x, c) in sides.items():
                delta = (mass if p == "G" else -mass) * (x-jack(totals(r, FIELDS[:2]))[0])
                g = base + delta
                cov = pooled + mass**2 * (c-covs[idx][:2,:2])
                choices[label] = dict(job=x, gap=g, delta=delta, gapSE=errors(cov),
                                      covariance=cov[0,1])
                extrema.setdefault(idx, [np.zeros(2)]).append(delta)
            rec["splits"][axis] = choices
        cases.append(rec)
    if replay is not None:
        require(set(replay) == set(cache), "extraneous cached periods")
    # Each flagged job contributes once at most, even X2 crystal twist 11.
    lo = base + sum(np.min(d, 0) for d in extrema.values())
    hi = base + sum(np.max(d, 0) for d in extrema.values())
    return dict(cases=cases, firstPeriod=cache, baseline=base, flaggedJobs=len(extrema),
                gapEnvelopeByEstimator=np.stack([lo, hi], 1))


def report(replay=None):
    source = load(SOURCE)
    require(len(source["flags"]) == 9, "expected the frozen nine flags")
    jobs, covs = records(source)
    panels = {"pooled": panel(jobs, covs)}
    for label, use_mala in [("HMC", False), ("MALA", True)]:
        panels[label] = panel({i:r for i, r in jobs.items() if (i[0] in MALA) == use_mala}, covs)
    diff = method_difference(jobs)
    for label in ("all", "10", "11"):
        original = source["all"] if label == "all" else source["twists"][label]
        for field in FIELDS[:6]:
            for part in ("G", "C", "gap"):
                v = panels["pooled"][label][field][part]
                if field != "pinReg":
                    check(v, original[field][part]["value"])
                h, m = (panels[k][label][field][part] for k in ("HMC", "MALA"))
                check(v, [(2*h[0]+m[0])/3, np.hypot(2*h[1], m[1])/3])
                check(diff[label][field][part], [h[0]-m[0], np.hypot(h[1], m[1])])
    out = dict(source=SOURCE, covarianceOrder=FIELDS, estimatorOrder=FIELDS[:2],
               panels=panels, HMCminusMALA=diff, weights=source["weights"],
               sensitivity=stress(jobs, covs, source, replay))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, help="reuse first-period sums from an existing report")
    parser.add_argument("--out", type=Path, default=DATA / "sensitivity128r31.json")
    args = parser.parse_args()
    replay = None
    if args.replay:
        previous = json.loads(args.replay.read_text())
        require(previous["source"] == SOURCE, "wrong replay")
        replay = previous["sensitivity"]["firstPeriod"]
    out = report(replay)
    raw = json.dumps(out, allow_nan=False, default=lambda z: z.tolist(), separators=(",", ":"))
    tmp = args.out.with_suffix(".tmp")
    tmp.write_text(raw + "\n")
    tmp.replace(args.out)
    for label, group in [*out["panels"].items(), ("HMCminusMALA", out["HMCminusMALA"])]:
        print(label, *(f"{f} {np.round(group['all'][f]['gap'], 6)}" for f in FIELDS[:3]))
    print("One split at most per flagged job, E and bounded envelopes",
          out["sensitivity"]["gapEnvelopeByEstimator"])


if __name__ == "__main__":
    main()
