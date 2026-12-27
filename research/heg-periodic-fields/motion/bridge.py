"""Two-sided pinned comparisons. HMC by default, optional checked Langevin inputs for three.py. See motion/bridge.md."""

import argparse
import hashlib
import importlib
import json
import resource
import time
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit

from bounded import MASS, integrate
from uncertainty import _autocov, _blocks, _motion


# Last axes of a bank are (model, statistic). Keep the log density and
# the signed conditional weight separate to avoid unbounded density ratios.
LOG, W, E, T, BAL, L, R = range(7)
NAMES = ("energyA", "energyB", "gain", "kineticA", "kineticB", "balanceA", "balanceB",
         "ownA", "ownB", "ownGain", "pairedMinusOwn", "logZratio")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def mixture(x):
    return .5 * (x[0].mean(axis=(0, 1)) + x[1].mean(axis=(0, 1)))


def estimate(rows, diagnostics=False):
    lr = [z[..., 1, LOG] - z[..., 0, LOG] for z in rows]
    # Two expits rather than 1-expit preserve small reverse probabilities.
    def score(u):
        return expit(lr[0]-u).mean() - expit(u-lr[1]).mean()

    root = brentq(score, min(x.min() for x in lr)-2, max(x.max() for x in lr)+2,
                  xtol=2e-13, rtol=2e-15)
    post = [np.stack((expit(root-x), expit(x-root)), -1) for x in lr]
    curvature = mixture([p[..., 0]*p[..., 1] for p in post])
    require(curvature > 1.e-8 and abs(score(root)) < 1.e-9,
            "BAR has insufficient overlap or an unresolved root")
    wt = [2*p*z[..., W] for p,z in zip(post,rows)]
    den = mixture(wt)
    absden = mixture([abs(w) for w in wt])
    require(np.all(den > 1.e-8*absden), "unstable or negative projected norm")
    # Each model also has a direct estimate on its own stratum, reusing
    # exactly the bridge shifts. These are correlated controls.
    own = []
    for i, z in enumerate(rows):
        w = z[..., i, W]
        require(w.mean() > 1.e-8*abs(w).mean(), "unstable direct signed norm")
        own.append((w*z[..., i, E]).mean()/w.mean())
    obs = mixture([w[..., None]*z[..., E:BAL+1] for w,z in zip(wt,rows)])/den[:, None]
    a,b = obs[:, 0]
    direct = own[0]-own[1]
    vector = np.r_[a,b,a-b,obs[:, 1],obs[:, 2],own,direct,a-b-direct,root]
    require(np.isfinite(vector).all(), "nonfinite estimate")
    if not diagnostics:
        return vector

    # Influence of estimating log Z_B/Z_A, from implicit differentiation
    # of mean(p_B)-1/2. Center separately by source for long-run errors.
    resid = [w[..., None]*(z[..., E:BAL+1]-obs)/den[:, None] for z,w in zip(rows,wt)]
    slope = mixture([h*np.stack((p[..., 1],-p[..., 0]), -1)[..., None]
                     for h,p in zip(resid,post)])
    influence = []
    detail = []
    for i,(z,p,h,w,d) in enumerate(zip(rows,post,resid,wt,lr)):
        dr = (p[..., 1]-.5)/curvature
        r = h + dr[..., None, None]*slope
        g = r[..., 0, 0]-r[..., 1, 0]
        # Factor two because the direct A and B ratios each use one stratum.
        control = np.zeros_like(w)
        control[..., i] = 2*z[..., i,W]*(z[..., i,E]-own[i])/z[..., i,W].mean()
        diff = control[..., 0]-control[..., 1]
        influence.append(np.concatenate((r[..., 0], g[..., None], r[..., 1], r[..., 2],
                       control, diff[..., None], (g-diff)[..., None], dr[..., None]), -1))
        flips = z[..., 0,L:R+1] != z[..., 1,L:R+1]
        detail.append(dict(otherPosterior=p[..., 1-i].mean(), normShare=.5*w.mean((0,1))/den,
                    logRatioQuantiles=np.quantile(d-root, [0,.01,.5,.99,1]),
                    maxAbsWeight=abs(w).max((0,1)),endpointFlips=flips.sum((0,1)),
                    changedProducts=np.count_nonzero(flips[...,0] != flips[...,1])))
    extra = dict(overlap=4*curvature, norm=den, meanSign=den/absden,
                 essFraction=den**2/mixture([w*w for w in wt]),
                 maxRelative=np.maximum(*[f["maxAbsWeight"] for f in detail])/den,
                 source=detail, barResidual=score(root))
    return vector, influence, extra


def jack(rows):
    value = estimate(rows)
    loo = []
    for i,z in enumerate(rows):
        leave = []
        for j in range(len(z)):
            v = list(rows)
            v[i] = np.delete(z,j,axis=0)
            leave.append(estimate(v))
        loo.append(np.stack(leave))
    return value, loo


def covariance(loo):
    return sum((len(v)-1)*np.cov(v.T, ddof=0) for v in loo)


def summarize(rows):
    for z in rows:
        require(z.ndim == 4 and z.shape[2:] == (2,7) and z.dtype == np.float64
                and np.isfinite(z).all(), "invalid row layout")
        m,t = z.shape[:2]
        require(m >= 6 and m%2 == 0 and t >= 16 and t%2 == 0,
                "need even chain counts >= 6 and even retained lengths >= 16")
    value, inf, diag = estimate(rows, True)
    _, loo = jack(rows)
    cov = covariance(loo)
    starts = [jack([z[k::2] for z in rows]) for k in (0,1)]
    times = [jack([np.split(z,2,axis=1)[k] for z in rows]) for k in (0,1)]
    startse = np.sqrt(sum(covariance(q).diagonal() for _,q in starts))
    timese = np.sqrt(covariance([a-b for a,b in zip(times[0][1],times[1][1])]).diagonal())
    sizes = [b for b in (4,16,64,256,512,1024,2048) if all(len(z[0]) >= 2*b for z in rows)]
    blocks = {str(b): .5*np.sqrt(sum(_blocks(x,b)/np.prod(x.shape[:2]) for x in inf))
              for b in sizes}
    lags = [_autocov(x)[1] for x in inf]
    lagse = np.linalg.norm([a["lagSE"] for a in lags],axis=0)/2
    stats = {}
    for j,k in enumerate(NAMES):
        stats[k] = dict(value=[value[j], np.sqrt(cov[j,j])],
                        start=[starts[0][0][j]-starts[1][0][j], startse[j]],
                        time=[times[0][0][j]-times[1][0][j], timese[j]],
                        lagSE=lagse[j], blocks={b:v[j] for b,v in blocks.items()},
                        maxBlockSE=max(v[j] for v in blocks.values()))
    diag.update(gainDeleted=[v[:,2] for v in loo], logZDeleted=[v[:,-1] for v in loo],
                gainTau=[a["tau"][2] for a in lags], gainLagLimit=[a["atLimit"][2] for a in lags],
                gainInfluenceQuantiles=[np.quantile(abs(x[...,2]-x[...,2].mean()),[.99,.999,1])
                                        for x in inf])
    flags = []
    if diag["overlap"] < .1 or diag["essFraction"].min() < .1:
        flags.append("low overlap or signed ESS")
    if diag["meanSign"].min() < .2 or diag["maxRelative"].max() > 100:
        flags.append("cancellation or weight tails")
    if any(diag["gainLagLimit"]):
        flags.append("gain lag window exhausted")
    for k in ("energyA","energyB","gain","balanceA","balanceB","pairedMinusOwn"):
        for f in (("start","time") if k.startswith("energy") or k == "gain"
                  else ("value","start","time")):
            a,se = stats[k][f]
            if abs(a) > max(3*se,1.e-8):
                flags.append(k+"/"+f)
    return dict(stats=stats, diagnostics=diag, covariance=cov[:3,:3], flags=flags)

def _sigma(s):
    require(s.p[0] > 0, "crystal width must be positive")
    width = np.sqrt(2/(s.n*s.p[0]))
    # Match the [-3,3]^2 image sum in grid/bounded.py. Refuse broad shifts.
    require(3.5*np.linalg.svd(s.cell,compute_uv=False).min() > 10*width,
            "wrapped Gaussian image cutoff needs extending")
    return width


def shifts(s, count, seed):
    rng = np.random.Generator(np.random.Philox(seed))
    a = rng.choice([0,-1,1],size=count,p=[MASS,(1-MASS)/2,(1-MASS)/2])
    f = rng.standard_normal((count,2))*_sigma(s) @ np.linalg.inv(s.cell)
    f -= np.rint(f)
    f[a!=0] = rng.uniform(-.5,.5,((a!=0).sum(),2))
    return a, f@s.cell


def log_gaussian(s, h):
    sig = _sigma(s)
    terms = [-.5*np.square((h+j@s.cell)/sig).sum(1)
             for j in np.array(list(product(range(-3,4), repeat=2)))]
    return np.logaddexp.reduce(terms) + np.log(np.linalg.det(s.cell)/(2*np.pi*sig**2))


def evaluate(s, x, potential, a=None, h=None):
    if a is None:
        l = r = s.ev(x,1)
        logq = 2*l[:,0]
        w = np.ones(len(x))
    else:
        half = h[:,None,:]/2
        center = x - a[:,None,None]*half
        l = s.ev(center-half,1)
        r = s.ev(center+half,1)
        mid = s.ev(center)[:,0]
        logq = np.logaddexp(np.log(MASS)+log_gaussian(s,h)+2*mid,
                   np.log((1-MASS)/2)+np.logaddexp(2*l[:,0],2*r[:,0]))
        w = l[:,1]*r[:,1]*np.exp(l[:,0]+r[:,0]-logq)
    require(np.all(abs(l[:,1]*r[:,1]) == 1), "zero endpoint needs unnormalized derivatives")
    require(np.max(abs(w)) <= 1/(1-MASS)+1e-9, "conditional weight exceeds bound")
    t = s.kinetic(l) if a is None else (s.kinetic(l)+s.kinetic(r))/2
    bal = t-s.K*np.einsum("ij,ij->i",l[:,5:],r[:,5:])
    return np.column_stack((logq,w,t+potential,t,bal,l[:,1],r[:,1]))


def rows_for(states, src, x, y, seed, chunk):
    s = states[src]
    z = x.reshape(-1,s.n,2)
    raw = y.reshape(len(z),8)
    potential = raw[:,1]-raw[:,2]
    crystal = s.spin=="polar"
    if crystal:
        anchor,h = shifts(s,len(z),seed)
    out = np.empty((len(z),2,7))
    for i in range(0,len(z),chunk):
        j = slice(i,i+chunk)
        extra = (anchor[j],h[j]) if crystal else ()
        for k,trial in enumerate(states):
            out[j,k] = evaluate(trial,z[j],potential[j],*extra)
    if not crystal:
        np.testing.assert_allclose(out[:,src,[E,T,BAL]],raw[:,1:4],rtol=1e-10,atol=1e-6)
    return out.reshape(*x.shape[:2],2,7)


def audit(s, x, y, seed, default):
    """Reevaluate retained pinned rows and independently replay the bounded sampler."""
    ids = np.linspace(0,x.shape[1]-1,4,dtype=int)
    z = x[:,ids].reshape(-1,s.n,2)
    raw = y[:,ids].reshape(-1,8)
    v = s.ev(z,2)
    t = s.kinetic(v)
    check = np.c_[t+v[:,4], t-s.K*(v[:,5:]**2).sum(1), v[:,4]]
    stored = np.c_[raw[:,4:6], raw[:,1]-raw[:,2]]
    np.testing.assert_allclose(check,stored,rtol=1.e-10,atol=1.e-5)
    ans = dict(pinnedMaxError=abs(check-stored).max(0))
    if s.spin=="polar":
        for vector in s.cell:
            u = s.ev(z[:4]+vector)
            np.testing.assert_array_equal(u[:,1],v[:4,1])
            np.testing.assert_allclose(u[:,0],v[:4,0],rtol=0.,atol=1.e-8)
        if default and s.fit:
            old,_ = integrate(s,z,raw,seed)
            a,h = shifts(s,len(z),seed)
            new = evaluate(s,z,stored[:,2],a,h)[:,W:BAL+1]
            np.testing.assert_allclose(new,old[:,:4],rtol=1.e-9,atol=1.e-5)
            ans["boundedMaxError"] = abs(new-old[:,:4]).max(0)
    return ans


def read_bank(key, d, s, per, seed, default, *, mala=False):
    require(d["name"] == key and d["valid"], "requires valid direct bank")
    if mala:
        require(d["algorithm"]=="MALA" and d["mala"] is True and d["rev"] is None
                and d["logRamp"] and d["thin"]==7 and d["burn"]==4096
                and d["step"]==[.112,.143] and d["jitter"]==0.
                and d["chainCount"]==12, "wrong Langevin protocol")
    else:
        require(not d.get("mala",False) and d.get("algorithm","HMC")=="HMC"
                and d["rev"] < 1.e-6, "requires valid direct HMC metadata")
    require(s.spin==d["spin"] and s.tw==d["tw"] and s.rs==d["rs"] and s.n==d["n"]
            and s.n in (64,128) and not s.domain and s.elastic is None,
            "unsupported trial, spin domain or elastic field")
    np.testing.assert_array_equal(s.p,d["p"])
    if s.spin=="gasP":
        np.testing.assert_array_equal(s.site,d["occupied"])
    with np.load(Path("work/day",key+".npz"),allow_pickle=False) as f:
        x,y = f["x"],f["rows"]
    m,t = d["chainCount"],d["count"]
    require(x.shape==(m,t,s.n,2) and y.shape==(m,t,8) and x.dtype==y.dtype==np.float64
            and np.isfinite(y).all(), "invalid day bank")
    if s.spin=="gasP":
        require((y[:,:,0]==1).all() and np.array_equal(y[:,:,1],y[:,:,4]),"not a direct gas bank")
    else:
        require((y[:,:,0]!=1).any(),"missing crystal translation weights")
    np.testing.assert_array_equal((np.diff(y[:,:,4],axis=1)!=0).sum(1), d["changes"])
    np.testing.assert_allclose(np.average(y[:,:,1],weights=y[:,:,0]),d["E"][0],
                               rtol=0.,atol=1.e-6)
    info = _motion(x,key)
    require(info["minFrequency"]>.2, "poorly moving input chains")
    require(16<=per<=t and per%2==0 and m>=6 and m%2==0, "invalid sample or chain count")
    if per<t:
        # Random systematic offset per chain, chosen independently of the state.
        offset = np.random.default_rng(seed+2).random((m,1))
        idx = ((np.arange(per)+offset)*t/per).astype(int)
        rows = (np.arange(m)[:,None],idx)
        x,y = x[rows],y[rows]
    info.update(audit(s,x,y,seed+4,default))
    model = d["fit"]
    digest = hashlib.sha256(Path("day/data",model+".json").read_bytes()).hexdigest() if model else None
    record = Path("motion/data",key+".json")
    if key.startswith("mx") or record.exists():
        manifest = json.loads(record.read_text())
        require(manifest["status"]=="complete" and manifest["cfg"]["sha"]==digest,
                "missing or stale motion bank model")
        for name, value in manifest["cfg"].items():
            if name!="sha":
                require(d["chainCount" if name=="chains" else name]==value,
                        "bank metadata mismatch: "+name)
    info.update(key=key,fit=model,modelSHA256=digest,bankE=d["E"],seed=d["seed"],
                chains=m,count=t,selected=per)
    return x,y,info


def run(a,b,seed,per=None,factory="joint2:trial",chunk=128):
    from plane import data
    require(a!=b and chunk>0 and seed>=0,"need two distinct banks, positive chunk and valid seed")
    require(all(Path(k).name==k for k in (a,b)), "expected bank keys")
    meta = [data(k) for k in (a,b)]
    for key in ("n","rs","spin","tw"):
        require(meta[0][key]==meta[1][key], "mismatched "+key)
    require(meta[0]["spin"] in ("gasP","polar"),"requires polarized fluid or crystal")
    streams = [d["seed"] for d in meta]
    if meta[0]["spin"]=="polar":
        streams += [d["seed"]+offset for d in meta for offset in (5000000,7100000)]
    require(len(set(streams))==len(streams) and set(streams).isdisjoint(range(seed,seed+6)),
            "duplicate input or analysis seed")
    module,name = factory.split(":")
    build = getattr(importlib.import_module(module),name)
    states = [build(d,d["fit"]) for d in meta]
    for k in ("L","cell"):
        np.testing.assert_array_equal(getattr(states[0],k),getattr(states[1],k))
    selected = min(d["count"] for d in meta) if per is None else per
    parts, records, hashes = [],[],set()
    for i,(key,d,s) in enumerate(zip((a,b),meta,states)):
        x,y,info = read_bank(key,d,s,selected,seed+i,factory=="joint2:trial")
        ids = info.pop("chainIDs")
        require(len(set(ids))==len(ids) and hashes.isdisjoint(ids),"repeated coordinate paths")
        hashes.update(ids)
        info["chainIDHash"] = hashlib.sha256("".join(ids).encode()).hexdigest()
        parts.append(rows_for(states,i,x,y,seed+i,chunk))
        records.append(info)
        del x,y
    report = summarize(parts)
    report.update(sources=records,seed=seed,samplesPerChain=selected,factory=factory,
                  **{k:meta[0][k] for k in ("n","rs","spin","tw")})
    return report

def selftest():
    # Enumerate the finite torus Z3 in the translation coordinate. Each
    # unnormalized joint proposal has rational masses in units of 1/40.
    psi = np.array([[[2,-1,1],[1,1,-1]],[[1,2,-1],[-1,2,2]]],float)
    el = np.array([[[1,2,0],[3,2,2]],[[2,5,3],[4,2,1]]],float)
    g = np.array([[2,.5,.5],[1,.5,1.5]])
    u,x,h = np.indices((2,3,3)).reshape(3,-1)
    left,right = (x-h)%3,(x+h)%3
    m,l,r = [psi[:,u,k].T for k in (x,left,right)]
    energy = (el[:,u,left]+el[:,u,right]).T/2
    q = MASS*g[:,h].T*m**2 + (1-MASS)/2*(l**2+r**2)
    z = np.stack((np.log(q),l*r/q,energy,energy,0*energy,np.sign(l),np.sign(r)),axis=2)
    count = np.rint(40*q).astype(int)
    np.testing.assert_allclose(count/40,q,rtol=0,atol=1e-13)
    rows = [np.repeat(z,c,axis=0)[None] for c in count.T]
    got = estimate(rows)
    proj = psi.sum(2)
    expected = (proj*(psi*el).sum(2)).sum(1)/(proj**2).sum(1)
    true_ratio = np.log((psi[1]**2).sum()/(psi[0]**2).sum())
    np.testing.assert_allclose(got[[0,1,7,8,-1]], np.r_[expected,expected,true_ratio],
                               rtol=0,atol=2e-12)
    wrong = [a.copy() for a in rows]
    for a in wrong:
        a[...,W] = abs(a[...,W])
    unsigned = estimate(wrong)[:2]
    require(np.max(abs(unsigned-expected))>.01, "toy needs signed cancellation")
    for a in rows:
        a[...,1,LOG] += 750.
    scaled = estimate(rows)
    np.testing.assert_allclose(scaled[:-1],got[:-1],rtol=0,atol=2e-10)
    np.testing.assert_allclose(scaled[-1],got[-1]+750,rtol=0,atol=2e-10)

    # Identical fluid laws with unequal independent chain counts. Exact
    # stratified SE follows by averaging the two independent source means.
    rng = np.random.default_rng(881907)
    fluid = []
    for n in (6,8):
        v = rng.normal(size=(n,32,1))
        a = np.ones((n,32,2,7))
        a[...,E] = v
        a[...,T] = v
        a[...,BAL] = 0.
        fluid.append(a)
    ans = summarize(fluid)
    se = np.sqrt(sum(a[...,0,E].mean(1).var(ddof=1)/len(a) for a in fluid))/2
    np.testing.assert_allclose(ans["stats"]["energyA"]["value"][1],se,atol=1e-12,rtol=0.)
    np.testing.assert_allclose(ans["stats"]["gain"]["value"],[0,0],atol=1e-12,rtol=0.)
    # One deletion leaves negative signed mass although the full norm is positive.
    bad = [a.copy() for a in fluid]
    bad[0][...,0,W] = -.1
    bad[0][0,:,0,W] = 2.
    bad[1][...,0,W] = -.1
    estimate(bad)
    def rejected(fn, message):
        try:
            fn()
        except ValueError as e:
            require(message in str(e),str(e))
            return True
        raise AssertionError("missing rejection for "+message)
    deletion = rejected(lambda: jack(bad),"projected norm")
    for i,a in enumerate(fluid):
        a[...,1,LOG] = 1200*(2*i-1)
    separation = rejected(lambda: estimate(fluid),"BAR")
    return dict(exact=expected, signed=got[:2], unsigned=unsigned, logZratio=got[-1],
                scaleError=abs(scaled[:-1]-got[:-1]).max(), identicalSE=se,
                deletionRejected=deletion, separationRejected=separation)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("A",nargs="?")
    parser.add_argument("B",nargs="?")
    parser.add_argument("seed",type=int,nargs="?")
    parser.add_argument("--per",type=int)
    parser.add_argument("--chunk",type=int,default=128)
    parser.add_argument("--factory",default="joint2:trial")
    parser.add_argument("--out")
    parser.add_argument("--test",action="store_true")
    a = parser.parse_args()
    if a.test:
        require(a.A is None, "--test takes no banks")
        label = a.out or "bridgeCheck"
    else:
        require(a.seed is not None, "expected A B SEED")
        label = a.out or "bridge_"+a.A+"_"+a.B
    require(label and Path(label).name==label and label not in (a.A,a.B),"invalid output label")
    target = Path("motion/data",label+".json")
    target.parent.mkdir(exist_ok=True)
    if target.exists():
        require("cfg" not in json.loads(target.read_text()),"would replace motion bank record")
    start = time.monotonic()
    def save(state):
        state.update(seconds=time.monotonic()-start,
                     peakKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                     arguments=vars(a), evidence="research only")
        tmp = target.with_suffix(".tmp")
        tmp.write_text(json.dumps(state,allow_nan=False,indent=1,default=lambda x:x.tolist())+"\n")
        tmp.replace(target)
    try:
        r = selftest() if a.test else run(a.A,a.B,a.seed,a.per,a.factory,a.chunk)
        r["status"] = "warning" if r.get("flags") else "complete"
        save(r)
    except Exception as exc:
        save(dict(status="failed",reason=repr(exc)))
        raise
    if a.test:
        print(target,r)
    else:
        print(target,"A-B",r["stats"]["gain"],"overlap",r["diagnostics"]["overlap"],r["flags"])


if __name__=="__main__":
    main()

