"""Independent gradient-guide check for frozen polarized Refit fluids. See refitguide.md."""
import argparse
import json
import resource
import time
from pathlib import Path

import numpy as np

from control import check, jack, save
from direct import digest, key, settings
from gas import Gas
from plane import data
from stats31 import combine, ratio_rows, summarize
from umbrella import analyze, sample
from uncertainty import _motion

OUT = Path("motion/data")
WORK = Path("work/motion")
REFERENCE = {30: -31920., 31: -30960., 32: -30060., 33: -29220.}
FIELDS = ("E", "B", "coreE", "tailE", "coreB", "tailB", "mass", "hardB", "hardMass", "T", "Zratio")
JOINT = ("directE", "guideE", "partitionE", "directB", "guideB", "partitionB")


def read(name):
    return json.loads((OUT / (name + ".json")).read_text())


def direct(n, r, t, model, sha, stage):
    name = key("G", n, r, stage, t)
    d, log, old = data(name), read(name), read("stats_" + name)
    cfg = settings("G", n, r, stage, t, model, d["count"])
    assert log["status"] == "complete" and log["cfg"] == dict(cfg, sha=sha)
    assert all(d["chainCount" if k == "chains" else k] == v for k, v in cfg.items())
    assert d["valid"] and not d["legacy"] and d["rev"] < 1.e-6
    assert old["key"] == name and old["modelSHA256"] == sha and old["streams"] == [cfg["seed"]]
    with np.load(Path("work/day", name + ".npz"), allow_pickle=False) as f:
        x, y = f["x"], f["rows"]
    assert (y[:,:,0] == 1).all() and np.array_equal(y[:,:,1], y[:,:,4])
    assert np.array_equal(y[:,:,3], y[:,:,5])
    assert np.array_equal((np.diff(y[:,:,4], axis=1) != 0).sum(1), d["changes"])
    s = Gas(n, t, "gasP", model, r)
    assert s.p.tolist() == d["p"]
    np.testing.assert_array_equal(s.site, d["occupied"])
    return measure(s, name, cfg, x, y, old, True)


def guide(n, r, t, model, sha, rep, count, cached, *, burn=1376, paired_seed=None):
    # Same settings and streams as umbrella.run(..., fit=model, rep=rep).
    seed = 1650000 + 10000*rep + 2000*(n == 128) + 200*(r-30) + 100*t
    if paired_seed is not None:
        seed = paired_seed
    sampler = dict(chains=12, count=count, burn=burn, steps=6, step=.096 if n == 64 else .081)
    cfg = dict(n=n, rs=r, tw=t, fit=model, sha=sha, seed=seed, rep=rep, c=3*n, **sampler)
    name = f"guide{model}t1{t}s{rep}x{count}"
    if paired_seed is not None:
        name = f"paired{seed}b{burn}"+name
    path = WORK / (name + ".npz")
    s = Gas(n, t, "gasP", model, r)
    if path.exists() or cached:
        with np.load(path, allow_pickle=False) as f:
            meta = json.loads(f["meta"].item())
            assert meta["cfg"] == cfg, path
            x, y = f["x"], f["rows"]
    else:
        start = time.monotonic()
        x, rev, accept = sample(s, seed, cfg["c"], **sampler)
        print(name, "sample", accept.mean(1), time.monotonic()-start, flush=True)
        previous, y = analyze(s, x, cfg["c"])
        meta = dict(cfg=cfg, motion=previous["motion"], accept=accept, reversal=rev,
                    stats={k:previous["stats"][src] for k, src in
                           [("E","E"), ("B","balance"), ("hardB","tailBalance")]},
                    seconds=time.monotonic()-start, peakKiB=resource.getrusage(0).ru_maxrss)
        raw = json.dumps(meta, default=lambda z:z.tolist(), allow_nan=False)
        tmp = path.with_suffix(".tmp")
        with tmp.open("wb") as f:
            np.savez(f, x=x, rows=y, meta=raw)
        tmp.replace(path)
    return measure(s, name, cfg, x, y, meta, False)


def measure(s, name, cfg, x, y, old, is_direct):
    n, r, count = cfg["n"], cfg["rs"], cfg["count"]
    width = 4 if cfg.get("target") == "direct" else 8
    assert x.shape == (12,count,n,2) and y.shape == (12,count,width if is_direct else 7)
    assert x.dtype == y.dtype == np.float64 and np.isfinite(y).all()
    motion = _motion(x, name)
    assert motion == old["motion"] and motion["minFrequency"] > .3 and old["reversal"] < 1.e-6
    check(s.K, 5.e5/(n*r*r))
    idx = [0, count//8, count//2, count-1]
    z = s.ev(x[:,idx].reshape(-1,n,2), 2)
    t = s.kinetic(z)
    observed = np.c_[t+z[:,4], t, t-s.K*np.sum(z[:,5:]**2, axis=1)]
    err = abs(observed-y[:,idx,1:4].reshape(-1,3)).max(0)
    assert np.max(err) < 1.e-5, (name, err)
    w, e, kinetic, b = y[:,:,:4].transpose(2,0,1)
    c = 3*n
    a = (kinetic-b)/(s.K*c)
    assert a.min() >= 0 and w.min() > 0
    if not is_direct:
        check(a, y[:,:,4])
        check(w, 1/(1+a), 1.e-13)
        check(w*b, w*(kinetic+s.K*c)-s.K*c)
        np.testing.assert_array_equal(y[:,:,6], a > 10)
        check(y[:,:,5], b*(a > 10))
    core, tail = 10/(10+a), a/(10+a)
    de = e - REFERENCE[r]
    values = dict(E=e, B=b, coreE=core*de, tailE=tail*de, coreB=core*b,
                  tailB=tail*b, mass=tail, hardB=b*(a > 10), hardMass=a > 10,
                  T=kinetic, Zratio=1+a)
    assert tuple(values) == FIELDS
    result = summarize({k:ratio_rows(v,w) for k,v in values.items()})
    stats = result["stats"]
    for k in (("E","B") if is_direct else ("E","B","hardB")):
        check(stats[k]["value"], old["stats"][k]["value"])
    mu, z = jack(result["sums"])
    cov = z.T @ z
    check(np.sqrt(cov.diagonal()), [stats[k]["value"][1] for k in FIELDS])
    check(mu[:2], [REFERENCE[r]+mu[2]+mu[3],mu[4]+mu[5]])
    check(mu[-1], 1+(mu[-2]-mu[1])/(s.K*c))
    if not is_direct:
        check(mu[-1], 1/w.mean())
    peaks = {}
    for j,k in enumerate(FIELDS[:2]):
        u = w*(values[k]-mu[j])/w.mean()
        p = np.unravel_index(np.argmax(abs(u)),u.shape)
        peaks[k] = dict(index=list(p), signed=u[p], share=u[p]**2/(u*u).sum(),
                        highShare=(u[a > 10]**2).sum()/(u*u).sum(),
                        chainShare=np.max(z[:,j]**2)/cov[j,j])
    info = dict(key=name, cfg=cfg, motion=motion, error=err, reversal=old["reversal"],
                accept=old["accept"], seconds=old["seconds"], peakKiB=old["peakKiB"],
                weight=result["weights"]["E"], weightQuantiles=np.quantile(w,[0,.001,.05,.5,.95,1]),
                qOverC=np.quantile(a,[.5,.95,.99,.999,1]), highCounts=(a>10).sum(1), peaks=peaks,
                values={k:v["value"] for k,v in stats.items()},
                tau={k:v["tau"] for k,v in stats.items()}, lagLimit=[k for k,v in stats.items() if v["lagLimit"]],
                energyESSperSecond=w.size/(old["seconds"]*stats["E"]["tau"]),
                diagnostics={k:stats[k] for k in ("E","B")})
    print(name, "E B", info["values"]["E"], info["values"]["B"], flush=True)
    return dict(stats=stats, cov=cov, info=info)


def compare(rows, ref):
    def pool(arm):
        src = [d for (a,_,_),d in rows.items() if a == arm]
        m = len(src)
        return ({k:combine([(1/m,d["stats"][k]) for d in src]) for k in FIELDS},
                sum(d["cov"] for d in src)/m**2)
    d, a = pool("direct")
    g, b = pool("guide")
    delta = {k:combine([(1,d[k]),(-1,g[k])]) for k in FIELDS}
    part = {}
    for k, offset in (("E",ref),("B",0.)):
        p = combine([(1,d["core"+k]), (1,g["tail"+k])])
        p["value"][0] += offset
        part[k] = p
        check(p["value"][0]-g[k]["value"][0], delta["core"+k]["value"][0])
        check(d[k]["value"][0]-p["value"][0], delta["tail"+k]["value"][0])
    # Three estimates share two independent sets of paths.
    u = np.eye(len(FIELDS))
    zero = np.zeros(len(FIELDS))
    D = np.array([u[0],zero,u[2],u[1],zero,u[4]])
    G = np.array([zero,u[0],u[3],zero,u[1],u[5]])
    cov = D @ a @ D.T + G @ b @ G.T
    check(np.sqrt(cov.diagonal()), [v[k]["value"][1] for k in ("E","B") for v in (d,g,part)])
    return dict(direct=d, guide=g, directMinusGuide=delta, partition=part, jointCovariance=cov,
                deltaCovariance=a+b)


def cell(n, r, args, seeds, paths):
    model = f"mxG{n}r{r}Refit"
    sha = digest(model)
    fit = read(model)
    assert fit["modelSHA256"] == sha and fit["phase"] == "G"
    def register(seed, ids):
        assert seed not in seeds and len(ids) == len(set(ids)) == 12 and not paths.intersection(ids)
        seeds.add(seed)
        paths.update(ids)
    assert {v["key"] for v in fit["inputs"]} == {
        f"gridG{n}r{r}{stage}1{t}" for stage in "TUV" for t in (0,1)}
    for v in fit["inputs"]:
        seed, = v["seeds"]
        register(seed, v["chainDigests"])
    jobs = {}
    for arm, reps in (("direct",["R0","R1"]), ("guide",args.rep)):
        for i in reps:
            for t in (0,1):
                row = (direct(n,r,t,model,sha,i) if arm == "direct" else
                       guide(n,r,t,model,sha,i,args.count,args.cached))
                info = row["info"]
                register(info["cfg"]["seed"], info["motion"]["chainIDs"])
                jobs[arm,i,t] = row
    assert sha == digest(model)
    out = dict(n=n, rs=r, fit=model, modelSHA256=sha, reference=REFERENCE[r], fields=FIELDS,
               jointOrder=JOINT, jobs=[v["info"] for v in jobs.values()],
               all=compare(jobs, REFERENCE[r]),
               twists={str(10+t):compare({k:v for k,v in jobs.items() if k[2]==t}, REFERENCE[r])
                       for t in (0,1)})
    out["guideSeconds"] = sum(v["info"]["seconds"] for k,v in jobs.items() if k[0]=="guide")
    out["peakKiB"] = resource.getrusage(0).ru_maxrss
    stem = f"refitGuide{n}r{r}s" + "_".join(map(str,args.rep)) + f"x{args.count}"
    save(OUT / (stem+".json"), out)
    for k in ("E","B"):
        print(stem, k, {a:out["all"][a][k]["value"] for a in
              ("direct","guide","partition","directMinusGuide")}, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cell", nargs=2, type=int, action="append", metavar=("N","RS"))
    parser.add_argument("--rep", nargs="+", type=int, default=[21,22])
    parser.add_argument("--count", type=int, default=4096)
    parser.add_argument("--cached", action="store_true", help="Fail on a missing guide bank")
    args = parser.parse_args()
    cells = [tuple(v) for v in (args.cell or [(64,31)])]
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert len(set(cells)) == len(cells)
    assert all(n in (64,128) and r in REFERENCE for n,r in cells)
    assert 21 <= min(args.rep) <= max(args.rep) <= 99 and len(set(args.rep)) == len(args.rep)
    assert args.count >= 64 and args.count%2 == 0
    seeds, paths = set(), set()
    for n,r in cells:
        cell(n, r, args, seeds, paths)
