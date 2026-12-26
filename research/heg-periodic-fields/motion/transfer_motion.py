"""Transfer one matched 128/31 Refit increment, then score on fresh local Refit draws."""

import argparse
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import resource
import time

import numpy as np

from direct import digest, key, settings
from densities import Basis
from joint2 import trial
from plane import data
from refit import DAY, OUT, TARGETS, exclusive, serialize
from stats31 import ratio_rows, summarize, pool
from uncertainty import _motion

CUT = 1e-10
ATTRS = ("n", "rs", "spin", "basis", "names", "params", "ceiling", "inverseWidth")
SOURCE = (128, 31)


def labels(p, n, r):
    return f"grid{p}{n}r{r}D", f"mx{p}{n}r{r}Refit", f"mx{p}{n}r{r}Transfer"


def report(name):
    return json.loads((OUT/(name+".json")).read_text())


def base(p, n, r):
    d = data(labels(p, n, r)[0])
    assert (d["spin"], d["n"], d["rs"]) == ("gasP" if p == "G" else "polar", n, r)
    assert d["basis"] == dict(mesh=n, cut=1.3) and len(d["names"]) == len(d["w"])
    assert not any(k in d for k in ("pattern", "elastic"))
    return d


def same_nodes(a, b):
    for k in ATTRS:
        assert a.get(k) == b.get(k), k
    assert len(a["w"]) == len(b["w"]) and np.isfinite(b["w"]).all()


def checked_fit(p, n, r):
    parent, tag, _ = labels(p, n, r)
    d, f, info = base(p, n, r), data(tag), report(tag)
    same_nodes(d, f)
    assert f["parent"] == info["parent"] == parent
    assert info["parentSHA256"] == digest(parent) and info["modelSHA256"] == digest(tag)
    assert info["forceStages"] == ["T", "U"] and info["metricStage"] == "V"
    assert info["metricPerChain"] == 24 and info["forcePerTwist"] == 12*(3584+4096)
    expected = {f"grid{p}{n}r{r}{stage}1{tw}" for stage in "TUV" for tw in (0, 1)}
    assert len(f["train"]) == len(info["inputs"]) == 6
    assert set(f["train"]) == {a["key"] for a in info["inputs"]} == expected
    return d, f, info


@lru_cache(None)
def prolongation():
    # Both bases are evaluated in the 128 cell. Only the interpolation knots differ.
    coarse, full = (Basis(128, mesh=m, cut=1.3) for m in (64, 128))
    columns = [coarse.expand(e, full) for e in np.eye(len(coarse.names))]
    P = np.column_stack(columns)
    is_pair = lambda b: np.array([name.startswith("pair_") for name in b.names])
    mask = is_pair(full)[:, None] != is_pair(coarse)[None, :]
    assert not P[mask].any()
    np.testing.assert_allclose(P.sum(1), 1, atol=1e-7, rtol=0)
    return coarse, full, P


@lru_cache(None)
def compressed(p):
    d, f, _ = checked_fit(p, *SOURCE)
    u = np.subtract(f["w"], d["w"])
    coarse, full, P = prolongation()
    assert full.names == d["names"]
    coeff, _, rank, sv = np.linalg.lstsq(P, u, rcond=CUT)
    lifted = P @ coeff
    np.testing.assert_allclose(lifted, coarse.expand(coeff, full), atol=1.e-10, rtol=0)
    # Forward check, independent of any past or future sampled bank.
    probe = np.random.default_rng(462031).normal(size=(2, 128, 2))
    a = coarse.ev(probe, coeff)
    b = full.ev(probe, lifted)
    err = float(np.max(abs(a-b)))
    assert err < 1.e-7
    diag = dict(rcond=CUT, dimensions=P.shape, rank=int(rank), largest=sv[0],
                smallestKept=sv[rank-1], kernelError=err,
                operatorSHA256=hashlib.sha256(P.tobytes()).hexdigest())
    for label in ("pair", "tri"):
        idx = np.array([name.startswith(label+"_") for name in full.names])
        source = np.linalg.norm(u[idx])
        loss = np.linalg.norm((u-lifted)[idx])
        diag[label] = dict(sourceNorm=source, residualNorm=loss,
                           relative=loss/source if source else None)
    return coeff, diag


def proposed(p, n, r):
    # Source data and the target D parameters are the only model inputs.
    source, source_fit, _ = labels(p, *SOURCE)
    a, b, _ = checked_fit(p, *SOURCE)
    parent, _, tag = labels(p, n, r)
    target = base(p, n, r)
    if n == 64:
        assert prolongation()[0].names == target["names"]
        u, diag = compressed(p)
    else:
        assert target["names"] == a["names"]
        u = np.subtract(b["w"], a["w"])
        diag = None
    scale = float(np.sqrt(r/31.))
    result = {k: target[k] for k in ATTRS if k in target}
    result.update(parent=parent, source=source_fit, train=b["train"],
                  w=np.add(target["w"], scale*u).tolist())
    same_nodes(target, result)
    meta = dict(name=tag, targetD=parent, phase=p, n=n, rs=r, scale=scale,
                source=source_fit, compression=diag, incrementNorm=np.linalg.norm(scale*u),
                inputs={k: digest(k) for k in (source, source_fit, parent)})
    return result, meta


def build(cells):
    jobs = [(p, n, r) for n, r in cells for p in "GC"]
    for p, n, r in jobs:
        tag = labels(p, n, r)[2]
        if any((root/(tag+".json")).exists() for root in (DAY, OUT)):
            raise FileExistsError(tag)
    for p, n, r in jobs:
        model, meta = proposed(p, n, r)
        tag = meta["name"]
        body = serialize(model)
        meta["modelSHA256"] = hashlib.sha256(body).hexdigest()
        meta["codeSHA256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
        log = serialize(meta)
        exclusive(DAY/(tag+".json"), body)
        exclusive(OUT/(tag+".json"), log)
        print(tag, "increment norm", meta["incrementNorm"], flush=True)


def models(p, n, r):
    d, fit, local = checked_fit(p, n, r)
    _, _, src = checked_fit(p, *SOURCE)
    parent, baseline, tag = labels(p, n, r)
    law, saved = data(tag), report(tag)
    expected, meta = proposed(p, n, r)
    assert saved["modelSHA256"] == digest(tag) and saved["inputs"] == meta["inputs"]
    same_nodes(d, law)
    assert all(law[k] == expected[k] for k in ("parent", "source", "train"))
    np.testing.assert_allclose(law["w"], expected["w"], atol=1.e-11, rtol=1.e-10)
    used = src["inputs"] + local["inputs"]
    forbidden = {u for b in used for u in b["seeds"]}
    paths = {u for b in used for u in b["chainDigests"]}
    return dict(D=parent, Refit=baseline, Transfer=tag), forbidden, paths


def load(p, n, r, stage, t, names, used, paths):
    k = key(p, n, r, stage, t)
    d = data(k)
    meta = report(k)
    cfg = meta["cfg"]
    assert d["valid"] and meta["status"] == "complete" and d["fit"] == names["Refit"]
    assert cfg == dict(settings(p, n, r, stage, t, d["fit"], d["count"]), sha=digest(d["fit"]))
    for field, value in cfg.items():
        if field != "sha":
            assert d["chainCount" if field == "chains" else field] == value, (k, field)
    assert d["rev"] is None if d.get("mala") else d["rev"] < 1.e-6
    assert max(meta["maxPinnedError"]) < 1.e-5
    streams = [d["seed"]]
    with np.load(Path("work/day", k+".npz"), allow_pickle=False) as f:
        x, y = f["x"], f["rows"]
    assert x.shape == (d["chainCount"], d["count"], n, 2)
    assert y.shape == x.shape[:2]+(8,) and x.dtype == y.dtype == np.float64
    assert np.isfinite(y).all()
    motion = _motion(x, k)
    assert motion["minFrequency"] > .30
    assert len(set(motion["chainIDs"])) == len(x) and not paths.intersection(motion["chainIDs"])
    paths.update(motion["chainIDs"])
    rows = {"": y}
    if p == "C":
        with np.load(Path("work/grid", "shift"+k+".npz"), allow_pickle=False) as f:
            z = f["rows"]
        assert z.shape == y.shape and z.dtype == y.dtype and np.isfinite(z).all()
        np.testing.assert_array_equal(z[:, :, 4:], y[:, :, 4:])
        assert abs(z[:, :, 0]).max() <= 1/.35+1.e-10
        assert meta["shiftSeed"] == d["seed"] + 7100000
        streams.extend((d["seed"] + 5000000, meta["shiftSeed"]))
        rows["bounded"] = z
    else:
        assert (y[:, :, 0] == 1).all()
        np.testing.assert_array_equal(y[:, :, 1], y[:, :, 4])
    assert not used.intersection(streams)
    used.update(streams)
    return k, d, x, rows, motion, streams


def point_check(d, names, basis, deltas, x, y):
    """Check product derivatives and local energies at a draw and two translated endpoints."""
    t = x.shape[1]//2
    samples = x[[0, -1], t]
    probe = np.concatenate([samples+h for h in ([0., 0.], [.09, -.13], [-.09, .13])])
    a = trial(d, names["Refit"])
    np.testing.assert_array_equal(a.p, d["p"])
    base_rows = a.ev(probe, 2)
    e = a.kinetic(base_rows)+base_rows[:, 4]
    saved = y[[0, -1], t, 4]
    np.testing.assert_allclose(e[:2], saved, atol=1.e-6, rtol=0)
    result = {"pinnedError":np.max(abs(e[:2]-saved))}
    for name, delta in deltas.items():
        b = trial(d, names[name])
        np.testing.assert_array_equal(a.p, b.p)
        np.testing.assert_array_equal(a.site, b.site)
        changed = b.ev(probe, 2)
        corr = basis.ev(probe, delta)
        np.testing.assert_array_equal(changed[:, 1], base_rows[:, 1])
        assert (abs(changed[:, 1]) == 1).all()
        g = corr[:, 2:]
        old_g = base_rows[:, 5:]
        # This is the pointwise product rule. The integrated identity below
        # does not hold configuration by configuration.
        direct = b.kinetic(changed) + changed[:, 4]
        predicted = e-a.K*(corr[:, 1]+np.sum((2*old_g+g)*g, axis=1))
        errors = dict(
            translation=np.max(abs(corr-np.tile(corr[:2], (3, 1)))),
            log=np.max(abs(changed[:, 0]-base_rows[:, 0]-corr[:, 0])),
            gradient=np.max(abs(changed[:, 5:]-old_g-g)),
            laplacian=np.max(abs(changed[:, 2]-base_rows[:, 2]-corr[:, 1])),
            energy=np.max(abs(direct-predicted)),
        )
        assert max(errors.values()) < 1.e-6, (name, errors)
        result[name] = errors
    return result


DIFF = dict(RefitGain={"D":1, "Refit":-1},
            TransferGain={"D":1, "Transfer":-1},
            RefitAdvantage={"Transfer":1, "Refit":-1})
LEVEL = ("Refit", "D", "Transfer")
FIELDS = (*LEVEL, *DIFF)


def score(n, r, p, stage, t, setup, streams, paths):
    start = time.monotonic()
    names, basis, deltas = setup
    k, d, x, rows, motion, seeds = load(p, n, r, stage, t, names, streams, paths)
    point = point_check(d, names, basis, deltas, x, rows[""])
    K = 5.e5/(n*r**2)
    items, overlap = {}, {}
    for prefix, y in rows.items():
        items[prefix+"Refit"] = ratio_rows(y[:, :, 1], y[:, :, 0])
    for name, delta in deltas.items():
        # Use a single stabilizing constant per bank for all chains/deletions.
        vals = []
        for chain in x:
            f = basis.ev(chain, delta)
            vals.append(np.column_stack((f[:, 0], K*np.einsum("ij,ij->i", f[:, 2:], f[:, 2:]))))
        log, cost = np.stack(vals).transpose(2, 0, 1)
        rw = np.exp(2*(log-log.max()))
        overlap[name] = dict(essFraction=rw.mean()**2/np.mean(rw*rw),
                             maxRelative=rw.max()/rw.mean(), sd=log.std(),
                             logRange=[log.min(),log.max()])
        for prefix, y in rows.items():
            items[prefix+name] = ratio_rows(y[:, :, 1]+cost, y[:, :, 0]*rw)

    forms = {}
    for prefix in ("", "bounded"):
        src = prefix if p == "C" else ""
        for level in LEVEL:
            forms[prefix+level] = {src+level: 1}
        for name, change in DIFF.items():
            forms[prefix+name] = {src+j:v for j,v in change.items()}
    if p == "C":
        for name in FIELDS:
            diff = dict(forms["bounded"+name])
            diff.update({j:-v for j,v in forms[name].items()})
            forms["shift"+name] = diff
    scores = summarize(items, forms)
    stats = scores["stats"]
    np.testing.assert_allclose(stats["Refit"]["value"], d["E"], atol=1.e-6, rtol=0)
    if p == "C":
        alt = json.loads(Path("grid/data", "shift"+k+".json").read_text())
        assert alt["key"] == k and alt["seed"] == seeds[-1]
        for a, b in (("boundedRefit", "new"), ("shiftRefit", "shift")):
            np.testing.assert_allclose(stats[a]["value"], alt[b]["value"], atol=1.e-6, rtol=0)
    if (n,r) == SOURCE:
        for prefix in ("", "bounded"):
            np.testing.assert_allclose(stats[prefix+"RefitAdvantage"]["value"], [0,0],
                                       atol=1.e-7, rtol=0)
    for prefix in ("", "bounded"):
        gain = stats[prefix+"RefitGain"]["value"][0]-stats[prefix+"TransferGain"]["value"][0]
        np.testing.assert_allclose(gain, stats[prefix+"RefitAdvantage"]["value"][0],
                                   atol=1.e-8, rtol=0)
    print(k, "Refit and Transfer savings over D", stats["RefitGain"]["value"],
          stats["TransferGain"]["value"], flush=True)
    scores.update(key=k, streams=seeds, motion=motion, overlap=overlap, point=point,
                  seconds=time.monotonic()-start)
    return scores


def score_cell(n, r, stages, out):
    start = time.monotonic()
    records, model_info = {}, {}
    streams, paths = set(), set()
    basis = Basis(n, mesh=n, cut=1.3)
    setups = {}
    for p in "GC":
        names, used, history = models(p, n, r)
        streams.update(used)
        paths.update(history)
        assert all(data(name)["names"] == basis.names for name in names.values())
        base_w = data(names["Refit"])["w"]
        deltas = {j:np.subtract(data(names[j])["w"], base_w) for j in ("D","Transfer")}
        setups[p] = names, basis, deltas
        model_info[p] = {j:dict(fit=k, sha256=digest(k)) for j,k in names.items()}
    for i in stages:
        for p in "GC":
            for t in (0, 1):
                records[i,p,t] = score(n, r, p, i, t, setups[p], streams, paths)
    fields = [pre+j for pre in ("", "bounded") for j in FIELDS]
    result = pool(records, fields)
    result.update(
        n=n, rs=r, calibration=(n,r)==SOURCE, stages=stages, models=model_info,
        estimates={a["key"]:a for a in records.values()},
        minOverlap=min(o["essFraction"] for a in records.values() for o in a["overlap"].values()),
        minSigned=min(o["ESS"] for a in records.values() for o in a["weights"].values()),
        minDelete=min(o["minDelete"] for a in records.values() for o in a["weights"].values()),
        maxRelative=max(o["maxRelative"] for a in records.values() for o in a["weights"].values()),
        codeSHA256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        seconds=time.monotonic()-start, peakKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    exclusive(out, serialize(result))
    print(out, "Refit advantage", *[result["all"]["RefitAdvantage"][p]["value"]
                                     for p in ("G","C","gap")], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["make", "test"])
    parser.add_argument("--cell", nargs=2, type=int, metavar=("N","RS"), action="append")
    parser.add_argument("--stage", nargs="+", help="one or more matched direct Refit stages, e.g. R0 R1")
    a = parser.parse_args()
    cells = [tuple(c) for c in a.cell] if a.cell else TARGETS
    if len(cells) != len(set(cells)) or any(c not in TARGETS+[SOURCE] for c in cells):
        parser.error("Use distinct N=64 or 128 cells at rs=30 to 33")
    OUT.mkdir(parents=True, exist_ok=True)
    if a.mode == "make":
        if a.stage:
            parser.error("No test banks enter model creation")
        build(cells)
        return
    if not a.stage or len(a.stage) != len(set(a.stage)):
        parser.error("Choose distinct direct stages with --stage")
    stages = sorted(a.stage)
    if any(len(z)!=2 or z[0] not in "ABCDEFGHIJKLMNPQRSTUVWYZ" or not z[1].isdigit() for z in stages):
        parser.error("Expected two-character direct stages, excluding Cross X")
    jobs = []
    for n, r in cells:
        path = OUT/f"transfer{n}r{r}{''.join(stages)}.json"
        if path.exists():
            raise FileExistsError(path)
        jobs.append((n, r, path))
    for n, r, path in jobs:
        score_cell(n, r, stages, path)


if __name__ == "__main__":
    main()
