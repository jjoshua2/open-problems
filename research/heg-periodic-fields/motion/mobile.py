"""Probe occupancy of q>30N on the Refit fluid with two direct Metropolis kernels."""
import argparse
import hashlib
import json
import resource
import time
from pathlib import Path

import numpy as np

from control import check, save
from direct import digest, settings
from gas import Gas
from refitguide import OUT, WORK, read
from stats31 import combine, ratio_rows, summarize
from umbrella import leap, q
from uncertainty import _motion

FIELDS = ("hardMass", "E", "T", "B", "hardB")


def sample(s, cfg):
    m, count = cfg["chains"], cfg["count"]
    rng = np.random.Generator(np.random.PCG64DXSM(cfg["seed"]))
    x = s.guarded(rng, m)
    z = s.ev(x)
    assert np.isfinite(z).all() and (z[:,1] != 0).all()
    X = np.empty((m,count,s.n,2))
    trace = np.empty((m,count,3))
    acc, entries, exits = np.zeros((3,2,m), dtype=int)
    reverse = 0.
    for i in range(-cfg["burn"], count):
        v = rng.normal(size=z[:,5:].shape)
        h = cfg["step"]*rng.uniform(.84,1.16,(m,1))
        args = h, cfg["steps"], cfg["c"]
        y,u,p = leap(s,x,z,v,*args)
        if i in (-cfg["burn"], 0, count//2, count-1):
            xr,_,vr = leap(s,y,u,p,*args)
            err = np.array([abs(xr-x).max(),abs(vr-v).max()])
            assert np.max(err)<1.e-6, err
            reverse = max(reverse, err.max())

        def mh(y,u,change,k):
            # Direct log density throughout. The taper only affects the proposal.
            lr = 2*(u[:,0]-z[:,0])+change
            assert not np.isnan(lr).any() and not np.isposinf(lr).any()
            take = np.log(rng.random(m)) < lr
            if i >= 0:
                before, after = q(z)>30*s.n, q(u)>30*s.n
                acc[k] += take
                entries[k] += take & ~before & after
                exits[k] += take & before & ~after
            x[take], z[take] = y[take], u[take]
            assert (z[:,1]!=0).all()

        mh(y,u,.5*((v-p)*(v+p)).sum(1),0)
        y = x + cfg["sigma"]*rng.normal(size=x.shape)
        mh(y,s.ev(y),0.,1)
        if i >= 0:
            X[:,i] = x
            trace[:,i,:2],trace[:,i,2] = z[:,:2],q(z)
    return X, trace, dict(reversal=reverse, accept=acc/count, proposalEntries=entries,
                          proposalExits=exits, attempts=s.attempts)


def residence(high):
    # Runs touching either time boundary are censored. Entries require an observed low.
    lengths = []
    for row in high:
        edges = np.flatnonzero(np.diff(np.r_[False,row,False]))
        lengths.append(edges[1::2]-edges[::2])
    durations = np.concatenate(lengths)
    assert durations.sum() == high.sum()
    return dict(counts=high.sum(1), entries=(~high[:,:-1] & high[:,1:]).sum(1),
                exits=(high[:,:-1] & ~high[:,1:]).sum(1),
                left=high[:,0], right=high[:,-1], runs=len(durations),
                maxRun=max(durations,default=0), meanRun=durations.mean() if len(durations) else None,
                lengths=lengths)


def report(y,n,r,seconds):
    w,e,t,b = y[:,:,:4].transpose(2,0,1)
    a = (t-b)/((5.e5/n/r**2)*(3*n))
    assert a.min()>=0 and w.min()>0
    high = a>10
    v = dict(hardMass=high,E=e,T=t,B=b,hardB=high*b)
    result = summarize({k:ratio_rows(f,w) for k,f in v.items()})
    stats = result["stats"]
    for item in stats.values():
        ess = w.size/item["tau"] if item["influenceVariance"] else None
        item.update(ess=ess, essPerSecond=ess/seconds if ess else None)
    return dict(stats=stats, residence=residence(high), maxQoverC=a.max(),
                weights=result["weights"]["E"])


def mobile(cfg, cached):
    n,r,t,m,count = (cfg[k] for k in ("n","rs","tw","chains","count"))
    name = f"mobile{n}r{r}b{cfg['rep']}t1{t}x{count}"
    if cfg.get("paired"):
        name = f"paired{cfg['seed']}b{cfg['burn']}"+name
    path = WORK/(name+".npz")
    s = Gas(n,t,"gasP",cfg["fit"],r)
    if cached or path.exists():
        with np.load(path, allow_pickle=False) as f:
            meta = json.loads(f["meta"].item())
            assert meta["cfg"] == cfg, name
            x,y = f["x"],f["rows"]
    else:
        start = time.monotonic()
        x,trace,meta = sample(s,cfg)
        y = np.empty((m,count,4))
        for j,chain in enumerate(x):
            z = s.ev(chain,2)
            check(z[:,:2],trace[j,:,:2])
            check(q(z),trace[j,:,2])
            kinetic = s.kinetic(z)
            y[j] = np.c_[np.ones(count),kinetic+z[:,4],kinetic,kinetic-s.K*q(z)]
        meta.update(cfg=cfg, motion=_motion(x,name), seconds=time.monotonic()-start,
                    peakKiB=resource.getrusage(0).ru_maxrss)
        assert digest(cfg["fit"]) == cfg["sha"] and np.isfinite(y).all()
        raw = json.dumps(meta, allow_nan=False, default=lambda a:a.tolist())
        tmp = path.with_suffix(".tmp")
        with tmp.open("wb") as f:
            np.savez(f,x=x,rows=y,meta=raw)
        tmp.replace(path)
    assert x.shape==(m,count,n,2) and y.shape==(m,count,4) and (y[:,:,0]==1).all()
    assert x.dtype==y.dtype==np.float64 and np.isfinite(y).all()
    assert meta["motion"]==_motion(x,name) and meta["motion"]["minFrequency"]>.3
    assert meta["reversal"]<1.e-6
    idx = [0,count//2,count-1]
    z = s.ev(x[:,idx].reshape(-1,n,2),2)
    kinetic = s.kinetic(z)
    check(np.c_[kinetic+z[:,4],kinetic,kinetic-s.K*q(z)],y[:,idx,1:].reshape(-1,3),1.e-5)
    meta.update(key=name, **report(y,n,r,meta["seconds"]))
    print(name,*(meta["stats"][k]["value"] for k in FIELDS),flush=True)
    return meta


def compare(old,jobs):
    d = {arm:{k:old[arm][k] for k in FIELDS} for arm in ("direct","guide")}
    d["mobile"] = {k:combine([(1/len(jobs),v["stats"][k]) for v in jobs]) for k in FIELDS}
    for a,b in (("mobile","direct"),("mobile","guide"),("direct","guide")):
        d[a+"Minus"+b.title()] = {k:combine([(1,d[a][k]),(-1,d[b][k])]) for k in FIELDS}
    return d


def run(n,r,reps,count,cached):
    source = f"refitGuide{n}r{r}s21_22x4096"
    raw = (OUT/(source+".json")).read_bytes()
    old = json.loads(raw)
    model = f"mxG{n}r{r}Refit"
    sha, fit = digest(model),read(model)
    assert old["fit"]==model and old["modelSHA256"]==sha==fit["modelSHA256"]
    seeds, paths = set(),set()
    def register(seed,ids):
        assert seed not in seeds and len(ids)==len(set(ids))==12 and not paths.intersection(ids)
        seeds.add(seed)
        paths.update(ids)
    for job in fit["inputs"]:
        seed, = job["seeds"]
        register(seed,job["chainDigests"])
    history = {}
    for job in old["jobs"]:
        cfg, k = job["cfg"], job["key"]
        t,seed = cfg["tw"],cfg["seed"]
        assert (cfg["n"],cfg["rs"],cfg["fit"],cfg["chains"])==(n,r,model,12) and t in (0,1)
        register(seed,job["motion"]["chainIDs"])
        guide = "rep" in cfg
        if guide:
            assert cfg["sha"]==sha and cfg["c"]==3*n and cfg["rep"] in (21,22)
            assert cfg["count"]==4096 and k==f"guide{model}t1{t}s{cfg['rep']}x4096"
            assert seed==1650000+10000*cfg["rep"]+2000*(n==128)+200*(r-30)+100*t
        else:
            assert cfg["name"]==k and cfg in [settings("G",n,r,j,t,model,cfg["count"]) for j in ("R0","R1")]
        # Optional historical banks provide unweighted residence times, never new samples.
        path = (WORK if guide else Path("work/day"))/(k+".npz")
        history[k] = None
        if path.exists():
            with np.load(path,allow_pickle=False) as f:
                prev = report(f["rows"],n,r,job["seconds"])
            for field in FIELDS:
                check(prev["stats"][field]["value"],job["values"][field])
            np.testing.assert_array_equal(prev["residence"]["counts"],job["highCounts"])
            history[k] = dict(residence=prev["residence"], hardMass=prev["stats"]["hardMass"])
    assert len(history)==len(old["jobs"])==8
    jobs = []
    for i in reps:
        for t in (0,1):
            seed = 48300000+10000*(n==128)+1000*(r-30)+10*i+t
            cfg = dict(n=n,rs=r,tw=t,rep=i,seed=seed,fit=model,sha=sha,chains=12,burn=1376,
                       count=count,steps=6,step=.096 if n==64 else .081,c=3*n,
                       sigma=.04*np.sqrt(64/n),target="direct")
            assert seed not in seeds
            job = mobile(cfg,cached)
            register(seed,job["motion"]["chainIDs"])
            jobs.append(job)
    assert digest(model)==sha
    out = dict(source=source,sourceSHA256=hashlib.sha256(raw).hexdigest(),modelSHA256=sha,
               jobs=jobs,history=history,all=compare(old["all"],jobs),
               twists={str(10+t):compare(old["twists"][str(10+t)],
                        [j for j in jobs if j["cfg"]["tw"]==t]) for t in (0,1)},
               mobileSeconds=sum(j["seconds"] for j in jobs),peakKiB=resource.getrusage(0).ru_maxrss)
    name = f"mobile{n}r{r}b"+"_".join(map(str,reps))+f"x{count}"
    save(OUT/(name+".json"),out)
    print(name, "P(q>30N)", {k:v["hardMass"]["value"] for k,v in out["all"].items()},flush=True)


if __name__=="__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--cell",nargs=2,type=int,default=[64,31],metavar=("N","RS"))
    arg.add_argument("--rep",nargs="+",type=int,default=[0,1])
    arg.add_argument("--count",type=int,default=4096)
    arg.add_argument("--cached",action="store_true")
    args = arg.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert args.cell[0] in (64,128) and 30<=args.cell[1]<=33
    assert len(set(args.rep))==len(args.rep) and 0<=min(args.rep)<=max(args.rep)<=99
    assert args.count>=64 and args.count%2==0
    run(*args.cell,args.rep,args.count,args.cached)
