"""Combine full-bank directional contrasts and pair the two projection estimates."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import resource
import time

import numpy as np
import star


OUT = Path("motion/data")
PRIMARY = "starMinusTilted.triplet"
MONITOR = (PRIMARY, "star.power", "star.closure")


def read(path):
    return json.loads(path.read_text())


def save(path, summary):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(summary, allow_nan=False, separators=(",", ":")) + "\n")
    tmp.replace(path)


def difference(y, z, widths):
    """Bounded minus ordinary on the SAME frames, including the closure ratios."""
    def delta(width):
        def evaluate(v):
            groups = v.reshape(-1, width, *v.shape[2:]).sum(1)
            return star.jack(groups)
        return evaluate(z) - evaluate(y)

    return dict(estimate=star.pairs(delta(y.shape[1])), blockWidths=widths,
                maxBlockSE=star.fields(np.max([star.se(delta(b)) for b in widths], axis=0)))


def generate_crystal(d, paths):
    # Individual JSONs lack paired delete-chain shifts. Reuse a single pass
    # through the density modes for the two weights and all paired errors.
    tic = time.monotonic()
    k, c, t, n = d["name"], d["chainCount"], d["count"], d["n"]
    with np.load(Path("work/day", k+".npz"), allow_pickle=False) as f:
        x, y = f["x"], f["rows"]
    with np.load(Path("work/grid", "shift"+k+".npz"), allow_pickle=False) as f:
        z = f["rows"]
    assert x.shape == (c, t, n, 2) and y.shape == z.shape == (c, t, 8)
    assert x.dtype == y.dtype == z.dtype == np.float64
    np.testing.assert_array_equal(y[..., 4:], z[..., 4:])
    assert abs(z[..., 0]).max() <= 1/.35 + 1.e-9
    basis, info = star.triangles(n)
    flat = x.reshape(-1, n, 2)
    v = np.concatenate([star.moments(flat[j:j+128], basis) for j in range(0, len(flat), 128)])
    assert np.isfinite(v).all()
    v = v.reshape(c, t, 3, 4)
    base = dict(key=k, n=n, rs=d["rs"], fit=d["fit"], spin=d["spin"],
                seed=d["seed"], twist="1"+str(d["tw"]), chains=c, drawsPerChain=t,
                geometry=info, free=star.free(d, basis))
    a, b = (star.weighted(w[..., 0], v) for w in (y, z))
    s = star.diagnostics(y[..., 0], a)
    u = star.diagnostics(z[..., 0], b)
    assert s["blockWidths"] == u["blockWidths"] and s["blockWidths"]
    ordered = (dict(shifted=False, **s), dict(shifted=True, **u),
               dict(shifted="pairedDifference", **difference(a, b, s["blockWidths"])))
    for p, obj in zip(paths, ordered):
        if p.exists():
            prior = read(p)
            for name in ("estimate", "maxBlockSE"):
                for metric, val in obj[name].items():
                    np.testing.assert_allclose(prior[name][metric], val, atol=2e-13, rtol=1e-10)
        else:
            save(p, dict(**base, **obj, sharedPass=True, seconds=time.monotonic()-tic,
                         peakKiB=resource.getrusage(0).ru_maxrss))


def load(p, n, r, stage, tw, generate):
    k = f"mx{p}{n}r{r}{stage}1{tw}"
    meta = read(OUT / (k+".json"))
    d = read(Path("day/data", k+".json"))
    cfg = meta["cfg"]
    assert meta["status"] == "complete" and d["valid"]
    assert d["name"] == k and d["n"] == n and d["rs"] == r and d["tw"] == tw
    assert d["spin"] == ("gasP" if p == "G" else "polar")
    assert d["p"][101] == tw and d["p"][104] == 1
    assert cfg["sha"] == sha256(Path("day/data", d["fit"]+".json").read_bytes()).hexdigest()
    for a, v in cfg.items():
        if a != "sha":
            assert d["chainCount" if a == "chains" else a] == v, (k, a)
    streams = [d["seed"]]
    paths = [OUT / ("star_"+k+".json")]
    if p == "C":
        assert meta["shiftSeed"] == d["seed"]+7100000
        streams.extend([d["seed"]+5000000, meta["shiftSeed"]])
        paths.extend(OUT / (prefix+k+".json") for prefix in ("star_shift_", "star_pair_"))
    if generate and not all(path.exists() for path in paths):
        print("Generating", k, flush=True)
        if p == "C":
            generate_crystal(d, paths)
        else:
            save(paths[0], star.measure(k))
    for path in paths:
        if not path.exists():
            raise FileNotFoundError(f"{path} missing. Use --generate with the full banks.")
    records = [read(path) for path in paths]
    for row, flag in zip(records, (False, True, "pairedDifference")):
        assert row["key"] == k and row["shifted"] == flag and row["twist"] == f"1{tw}"
        assert all(row[a] == d[a] for a in ("n", "rs", "seed", "fit", "spin"))
        assert (row["chains"], row["drawsPerChain"]) == (cfg["chains"], cfg["count"])
        assert row["free"] == records[0]["free"] and row["blockWidths"]
        for m in star.METRICS:
            val = row["estimate"]
            np.testing.assert_allclose(val["starMinusTilted."+m][0],
                                       val["star."+m][0] - val["tilted."+m][0], atol=1.e-13)
    if p == "C":
        for m, (v, _) in records[2]["estimate"].items():
            np.testing.assert_allclose(v, records[1]["estimate"][m][0]-records[0]["estimate"][m][0],
                                       atol=1.e-13, rtol=0)
    ids = []
    stats = OUT / ("stats_"+k+".json")
    if stats.exists():
        a = read(stats)
        assert a["key"] == k and a["modelSHA256"] == cfg["sha"] and a["streams"] == streams
        np.testing.assert_allclose(records[0]["estimate"]["star.power"],
                                   a["stats"]["Bragg"]["value"], atol=2.e-11, rtol=0)
        ids = a["motion"]["chainIDs"]
        assert len(ids) == cfg["chains"]
    return records, streams, ids, cfg["sha"]


def combine(parts):
    """Linear combination of independent job estimates. Never mix two projections."""
    vv, bb = {}, {}
    for metric in parts[0][1]["estimate"]:
        v = sum(a*s["estimate"][metric][0] for a, s in parts)
        e = sum((a*s["estimate"][metric][1])**2 for a, s in parts)**.5
        vv[metric] = [v, e]
        bb[metric] = sum((a*s["maxBlockSE"][metric])**2 for a, s in parts)**.5
    def var(k):
        return vv[k][1]**2
    cov = (var("star.triplet") + var("tilted.triplet") - var(PRIMARY)) / 2
    return dict(estimate=vv, maxBlockSE=bb, covStarTiltTriplet=cov)


def pool(records, stages, twists):
    scale = 1/(len(stages)*len(twists))
    gas = [(scale, records[s, "G", t][0]) for s in stages for t in twists]
    def crystals(index, sign=1):
        return [(sign*scale, records[s, "C", t][index]) for s in stages for t in twists]
    free = {k: sum(a*j["free"][k] for a, j in gas) for k in gas[0][1]["free"]}
    ans = dict(G=combine(gas), C=combine(crystals(0)), gap=combine(gas+crystals(0, -1)),
               boundedC=combine(crystals(1)), boundedGap=combine(gas+crystals(1, -1)),
               shiftC=combine(crystals(2)), free=free)
    # The gas cancels entirely in boundedGap - gap = -shiftC.
    def variance(a, k):
        return ans[a]["estimate"][k][1]**2
    ans["covOrdinaryBoundedC"] = {
        k: (variance("C", k)+variance("boundedC", k)-variance("shiftC", k))/2
        for k in MONITOR}
    return ans


def sensitivity(records, stages):
    # Whole independent repetitions. Keep the primary within-job errors too.
    batches = [pool(records, [s], [0, 1]) for s in stages]
    result = {}
    for arm in ("G", "C", "gap", "boundedGap", "shiftC"):
        result[arm] = {}
        for k in MONITOR:
            v = np.array([a[arm]["estimate"][k][0] for a in batches])
            loo = (v.sum()-v)/(len(v)-1)
            result[arm][k] = dict(values=v.tolist(), betweenSE=float(v.std(ddof=1)/np.sqrt(len(v))),
                                  leaveOneRange=[float(loo.min()), float(loo.max())])
    return result


def run(n, rs, stages, generate=False):
    tic = time.monotonic()
    assert stages and len(set(stages)) == len(stages)
    records, jobs, warnings, seeds, ids, models = {}, [], {}, [], [], {}
    missing_ids = []
    for i in stages:
        assert len(i) == 2 and i[0].isalpha() and i[1].isdigit()
        for p in "GC":
            for t in (0, 1):
                rows, streams, hashes, sha = load(p, n, rs, i, t, generate)
                assert models.setdefault(p, sha) == sha
                seeds.extend(streams)
                ids.extend(hashes)
                k = rows[0]["key"]
                if not hashes:
                    missing_ids.append(k)
                jobs.append(k)
                records[i, p, t] = rows
                for row in rows[:2]:
                    if row["warnings"]:
                        warnings[("shift_" if row["shifted"] else "")+k] = row["warnings"]
        for t in (0, 1):
            assert records[i,"G",t][0]["free"] == records[i,"C",t][0]["free"]
    assert len(seeds) == len(set(seeds)) and len(ids) == len(set(ids))
    result = dict(n=n, rs=rs, stages=stages, jobs=jobs, models=models,
                  draws=sum(j[0]["chains"]*j[0]["drawsPerChain"] for j in records.values()),
                  equal=pool(records, stages, [0, 1]),
                  twists={f"1{t}": pool(records, stages, [t]) for t in (0, 1)},
                  warnings=warnings, missingChainIDs=missing_ids)
    if len(stages) > 1:
        result["sensitivity"] = sensitivity(records, stages)
    result.update(seconds=time.monotonic()-tic, peakKiB=resource.getrusage(0).ru_maxrss)
    name = f"starpool{n}r{rs}"+''.join(stages)
    save(OUT / (name+".json"), result)
    for arm in ("G", "C", "gap", "shiftC"):
        print(name, arm, PRIMARY, result["equal"][arm]["estimate"][PRIMARY], flush=True)
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n", type=int, required=True, choices=[64, 128])
    ap.add_argument("--rs", type=int, required=True, choices=[30, 31, 32, 33])
    ap.add_argument("--generate", action="store_true")
    ap.add_argument("stages", nargs="+")
    args = ap.parse_args()
    run(args.n, args.rs, args.stages, args.generate)
