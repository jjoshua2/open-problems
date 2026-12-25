"""Portable independent arithmetic for the signed trials, in µHa/e.

Default mode needs only Python and committed JSON. Only --export needs NumPy
and the native sample banks. Each row is sum(w), sum(w E), sum(w T) over
one chain, in that order. The sample weights may have either sign.
"""
import argparse
import hashlib
import json
import math
import statistics
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
TWISTS = ("10", "11")
CLOSE = {(64, 30), (64, 31), (128, 31)}


def read(name):
    return json.loads((DATA / (name + ".json")).read_text())


def sets():
    for n in (64, 128):
        for r in range(30, 34):
            yield n, r, "TUVWXYZ" if (n, r) in CLOSE else "TUV"


def keys():
    for n, r, stages in sets():
        for p in "GC":
            for s in stages + ("F" if (n, r) == (128, 30) else ""):
                for t in TWISTS:
                    yield f"grid{p}{n}r{r}{s}{t}"
    for s in ("Mala", "Frozen"):
        for t in TWISTS:
            yield "grid" + s + t


def export():
    import numpy as np

    integrity = read("integrity")
    out = {}
    for k in keys():
        with np.load(Path("work/day", k + ".npz"), allow_pickle=False) as data:
            y = data["rows"]
        assert y.dtype == np.float64 and y.shape[2] == 8
        w = y[:, :, 0]
        a = np.column_stack((w.sum(1), (w*y[:, :, 1]).sum(1), (w*y[:, :, 2]).sum(1)))
        out[k] = dict(seed=integrity[k]["seed"], drawsPerChain=y.shape[1], sums=a.tolist())
    (DATA / "chains.json").write_text(json.dumps(out, allow_nan=False, separators=(",", ":"))+"\n")


def ratio(groups, e=1., t=0.):
    """Independent jobs are strata. Retain the original size of the deleted stratum."""
    totals = [[(w, e*x+t*y) for w, x, y in g["sums"]] for g in groups]
    den = math.fsum(w for b in totals for w, _ in b)
    num = math.fsum(v for b in totals for _, v in b)
    assert den > 0
    var = 0.
    for b in totals:
        m = len(b)
        others = [row for block in totals if block is not b for row in block]
        loo = []
        for i in range(m):
            kept = b[:i] + b[i+1:]
            def combine(col):
                return math.fsum(x[col] for x in others) + m/(m-1)*math.fsum(x[col] for x in kept)
            assert combine(0) > 0
            loo.append(combine(1)/combine(0))
        var += (m-1)*statistics.pvariance(loo)
    return num/den, math.sqrt(var)


def contrast(a, b):
    return a[0]-b[0], math.hypot(a[1], b[1])


def mean(a, b):
    return (a[0]+b[0])/2, math.hypot(a[1], b[1])/2


def check(x, y):
    assert len(x) == len(y) == 2 and all(abs(u-v) < 2e-7 for u, v in zip(x, y)), (x, y)


def run():
    jobs = read("chains")
    sources = read("integrity")
    assert set(jobs) == set(keys())
    assert len(set(j["seed"] for j in jobs.values())) == len(jobs)
    for k, j in jobs.items():
        src = sources[k]
        folder = DATA.parents[1] / "day" / "data"
        meta = json.loads((folder / (k + ".json")).read_text())
        assert meta["valid"] and j["seed"] == src["seed"] == meta["seed"]
        assert meta["fit"] == src["fit"] and meta["chainCount"] == len(j["sums"])
        assert meta["count"] == j["drawsPerChain"]
        assert hashlib.sha256((folder / (meta["fit"]+".json")).read_bytes()).hexdigest() == src["modelSHA256"]
        check(ratio([j]), meta["E"])
        check(ratio([j], 0, 1), meta["T"])

    for name, jobs0 in (("Frozen", ["Frozen"]), ("Mala", ["Mala"]), ("Pooled", ["Frozen", "Mala"])):
        v = mean(*(ratio([jobs["grid"+s+t] for s in jobs0]) for t in TWISTS))
        check(v, read("frozen")[name]["average"]["E"])
        print("cap128", name, *v)

    tab, physics = read("digest"), read("physics")
    for n, r, all_stages in sets():
        row = tab[str(n)]["cells"][str(r)]
        phys = physics[str(n)][str(r)]
        assert row["pooledStages"] == all_stages

        def arm(p, t, s, a=1., b=0.):
            return ratio([jobs[f"grid{p}{n}r{r}{i}{t}"] for i in s], a, b)

        def gap(s, a=1., b=0.):
            return mean(*(contrast(arm("G", t, s, a, b), arm("C", t, s, a, b)) for t in TWISTS))

        for label, stages in (("primary", "TU"), ("confirmation", all_stages[2:]), ("pooled", all_stages)):
            ref = row[label]
            for p, phase in (("G", "fluid"), ("C", "crystal")):
                values = [arm(p, t, stages) for t in TWISTS]
                for t, v in zip(TWISTS, values):
                    check(v, ref["twists"][t][phase])
                check(mean(*values), ref[phase])
            check(gap(stages), ref["delta"])
        for field, a, b in (("gap", 1, 0), ("kinetic", 0, 1), ("potential", 1, -1), ("slope", -1/r, -1/r)):
            check(gap(all_stages, a, b), phys[field])
        if (n, r) == (128, 30):
            check(gap("F"), read("direct128r30F")["comparison"]["E"])
        print(n, r, *gap(all_stages))
    print("Verified", len(jobs), "jobs and", sum(len(j["sums"]) for j in jobs.values()), "chains")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--export", action="store_true")
    if p.parse_args().export:
        export()
    run()
