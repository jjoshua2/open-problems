"""Joint Cross, Flex and fixed-node amplitude comparison for polarized 128/31."""

import argparse
import hashlib
import json
from pathlib import Path
import resource
import time

import numpy as np
from scipy.special import expit

import bridge as br
from bridge import require, mixture, LOG, W, E, T, BAL, L, R
from direct import CROSS, digest, key
from joint2 import SCALAR, State, trial, envelope
from plane import data
from stats31 import combine
from uncertainty import _autocov, _blocks


NAMES = (*br.NAMES, "energyAmp", "ampGain", "overAmp")
GAINS = ("gain", "ampGain", "overAmp")
ENERGIES = ("energyA", "energyB", "energyAmp")
IDX = [NAMES.index(k) for k in GAINS]
OUT = Path("motion/data")


def save(label, result):
    path = OUT/(label+".json")
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(result,allow_nan=False,indent=1,default=lambda x:x.tolist())+"\n")
    tmp.replace(path)


def models(d, phase):
    tags = ["guide31"+phase+"Cross","mx"+phase+"flex","mx"+phase+"amp"]
    model = list(map(data,tags))
    base = model[0]
    require(digest(tags[0])==CROSS[phase],"wrong Cross version")
    require(d["fit"]==tags[0] and d["n"]==128 and d["rs"]==31 and
            d["spin"]==("gasP" if phase=="G" else "polar"),"wrong baseline")
    for m,k in zip(model[1:],("joint","amplitude")):
        require(m["parent"]==tags[0] and m["parentSHA256"]==CROSS[phase] and
                m["kind"]==k,"wrong branch or parent")
        for f in ("n","rs","spin","basis","names","w","ceiling","inverseWidth"):
            require(m.get(f)==base.get(f),"noncommon "+f)
    require(model[1]["train"]==model[2]["train"],"different Flex and Amp parents")
    states = [trial(d,tag) for tag in tags]
    a,b,m = states
    for s in states:
        require(not s.domain and s.elastic is None,"unexpected nonlocal terms")
        for name in ("L","cell","site","w"):
            np.testing.assert_array_equal(getattr(s,name),getattr(a,name))
        np.testing.assert_array_equal(s.p[73:81],s.p[81:89])
        for lo,hi in ((24,29),(32,39),(47,52),(55,62),(65,72)):
            require(not s.p[lo:hi].any(),"spin-labelled residual")
    fixed = np.ones(len(a.p),bool)
    fixed[SCALAR] = False
    np.testing.assert_array_equal(a.p[fixed],m.p[fixed])
    env = [envelope(d,tag) for tag in (tags[0],tags[2])]
    return states,env,tags,model[1]["train"]


def scalar(env,x):
    a,b = [State.ev(s,x) for s in env]
    return np.column_stack((b[:,0]-a[:,0],b[:,5:]-a[:,5:]))


def validate(states,env,x):
    a,b,m = states
    target = scalar(env,x)
    errors = []
    for shift in (np.zeros(2),[.319,-.233],[-.912,.048],.39*a.cell[0]+.16*a.cell[1]):
        y = x+shift
        z = scalar(env,y)
        l,r = a.ev(y),m.ev(y)
        require((l[:,1]!=0).all(),"zero in log-change check")
        np.testing.assert_array_equal(l[:,1],r[:,1])
        full = np.column_stack((r[:,0]-l[:,0],r[:,5:]-l[:,5:]))
        np.testing.assert_allclose(z,target,atol=1.e-8,rtol=0.)
        np.testing.assert_allclose(full,z,atol=1.e-7,rtol=0.)
        errors.append([abs(z-target).max(),abs(full-z).max()])
    return errors


def fast(s,x,v,common,a=None,h=None):
    # All logs omit exactly the same Fourier amplitude, even at translated rows.
    if a is None:
        l = r = State.ev(s,x,1)
        logq = 2*l[:,0]
        weight = np.ones(len(x))
    else:
        half = h[:,None,:]/2
        center = x-a[:,None,None]*half
        l = State.ev(s,center-half,1)
        r = State.ev(s,center+half,1)
        mid = State.ev(s,center)[:,0]
        logq = np.logaddexp(np.log(br.MASS)+br.log_gaussian(s,h)+2*mid,
                 np.log((1-br.MASS)/2)+np.logaddexp(2*l[:,0],2*r[:,0]))
        weight = l[:,1]*r[:,1]*np.exp(l[:,0]+r[:,0]-logq)
    require((abs(l[:,1]*r[:,1])==1).all() and abs(weight).max()<=1/(1-br.MASS)+1e-9,
            "zero endpoint or unbounded conditional weight")
    for z in ((l,) if a is None else (l,r)):
        z[:,2] += common[:,1]
        z[:,5:] += common[:,2:]
    t = s.kinetic(l) if a is None else .5*(s.kinetic(l)+s.kinetic(r))
    bal = t-s.K*np.einsum("ij,ij->i",l[:,5:],r[:,5:])
    return np.column_stack((logq,weight,t+v,t,bal,l[:,1],r[:,1]))


def collect(states,env,src,x,y,seed,chunk):
    owner = states[src]
    z = x.reshape(-1,128,2)
    v = (y[:,:,1]-y[:,:,2]).ravel()
    projected = owner.spin=="polar"
    if projected:
        anchor,h = br.shifts(owner,len(z),seed)
    # Two seven-field bridge rows plus (J, K |grad J|^2).
    rows = np.empty((len(z),16))
    checks = dict(scalarTranslations=validate(states,env,z[:12]),endpointErrors=[])
    for i in range(0,len(z),chunk):
        j = slice(i,i+chunk)
        extra = (anchor[j],h[j]) if projected else ()
        common = owner.basis.ev(z[j],owner.w)
        for k,s in enumerate(states[:2]):
            local = fast(s,z[j],v[j],common,*extra)
            rows[j,7*k:7*(k+1)] = local
            if not i:
                n = min(32,len(local))
                ref = br.evaluate(s,z[:n],v[:n],*[a[:n] for a in extra])
                ref[:,LOG] -= 2*common[:n,0]
                np.testing.assert_array_equal(local[:n,L:R+1],ref[:,L:R+1])
                np.testing.assert_allclose(local[:n,:2],ref[:,:2],rtol=0.,atol=1e-8)
                np.testing.assert_allclose(local[:n,E:BAL+1],ref[:,E:BAL+1],
                                           rtol=1e-9,atol=1e-5)
                checks["endpointErrors"].append(abs(local[:n]-ref).max(0))
        u = scalar(env,z[j])
        rows[j,14] = u[:,0]
        rows[j,15] = owner.K*np.einsum("ij,ij->i",u[:,1:],u[:,1:])
    require(np.isfinite(rows).all(),"nonfinite native result")
    if not projected:
        np.testing.assert_allclose(rows[:,7*src+E:7*src+BAL+1],
                                   y.reshape(-1,8)[:,1:4],atol=1e-6,rtol=1e-10)
    return rows.reshape(*x.shape[:2],16),checks


def estimate(rows,details=False):
    ab = [z[...,:14].reshape(*z.shape[:2],2,7) for z in rows]
    base = br.estimate(ab,details)
    if details:
        base,inf,diag = base
    # Solve BAR only for the two sampled strata. Amp shares the Cross posterior.
    root = base[-1]
    peak = max(z[...,14].max() for z in rows)
    Wm, Em, post, ratios = [],[],[],[]
    for z in rows:
        d = z[...,7+LOG]-z[...,LOG]-root
        post.append(expit(d))
        ratios.append(np.exp(2*(z[...,14]-peak)))
        Wm.append(2*expit(-d)*z[...,W]*ratios[-1])
        Em.append(z[...,E]+z[...,15])
    den = mixture(Wm)
    mag = mixture([abs(w) for w in Wm])
    require(den>1e-8*mag,"unstable amplitude signed norm")
    energy = mixture([w*v for w,v in zip(Wm,Em)])/den
    value = np.r_[base,energy,base[0]-energy,energy-base[1]]
    if not details:
        return value
    # d log p_A / d log(Z_B/Z_A) = p_B. The common exponential shift
    # cancels in the ratio. The last influence from bridge is that of log Z.
    H = [w*(v-energy)/den for w,v in zip(Wm,Em)]
    slope = mixture([h*p for h,p in zip(H,post)])
    influence = []
    for h,j in zip(H,inf):
        r = h+slope*j[...,-1]
        influence.append(np.concatenate((j,r[...,None],(j[...,0]-r)[...,None],
                                          (r-j[...,1])[...,None]),axis=-1))
    diag.update(ampESS=den**2/mixture([w*w for w in Wm]),
                ampMaxRelative=max(abs(w).max() for w in Wm)/den,ampMeanSign=den/mag,
                ampNormShare=[.5*w.mean()/den for w in Wm], ampPeakLogChange=peak,
                ampLogChangeSD=[z[...,14].std() for z in rows],
                scalarFraction=mixture(ratios)**2/mixture([r*r for r in ratios]),
                ampMeanPrice=mixture([w*z[...,15] for w,z in zip(Wm,rows)])/den)
    return value,influence,diag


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
        require(z.ndim == 3 and z.shape[2] == 16 and z.dtype == np.float64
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
    diag.update(gainDeleted=[v[:,IDX] for v in loo], logZDeleted=[v[:,NAMES.index("logZratio")] for v in loo],
                gainTau=[np.asarray(a["tau"])[IDX] for a in lags], gainLagLimit=[np.asarray(a["atLimit"])[IDX] for a in lags],
                gainInfluenceQuantiles=[np.quantile(abs(x[...,IDX]-x[...,IDX].mean((0,1))),
                                                   [.99,.999,1],axis=(0,1))
                                        for x in inf])
    flags = []
    if diag["overlap"] < .1 or diag["essFraction"].min() < .1:
        flags.append("low overlap or signed ESS")
    if diag["meanSign"].min() < .2 or diag["maxRelative"].max() > 100:
        flags.append("cancellation or weight tails")
    if diag["ampESS"] < .1 or diag["ampMeanSign"] < .2 or diag["ampMaxRelative"] > 100:
        flags.append("poor Amp overlap, cancellation or tails")
    if np.any(diag["gainLagLimit"]):
        flags.append("gain lag window exhausted")
    for k in (*ENERGIES,*GAINS,"balanceA","balanceB","pairedMinusOwn"):
        for f in (("start","time") if k.startswith("energy") or k in GAINS
                  else ("value","start","time")):
            a,se = stats[k][f]
            if abs(a) > max(3*se,1.e-8):
                flags.append(k+"/"+f)
    # The 3rd gain is the difference of the other two, including at block level.
    def gain_cov(se):
        v,a,b = se[IDX]**2
        c = (v-a-b)/2
        return np.array([[v,a+c,b+c],[a+c,a,c],[b+c,c,b]])
    ei = [NAMES.index(k) for k in ENERGIES]
    return dict(stats=stats, diagnostics=diag, covariance=cov[:3,:3], flags=flags,
                gains=GAINS, gainCov=cov[np.ix_(IDX,IDX)],
                energies=ENERGIES, energyCov=cov[np.ix_(ei,ei)],
                blockGainCov={b:gain_cov(v) for b,v in blocks.items()})


def run(phase,rep,t,per,chunk,reuse):
    begin = time.monotonic()
    keys = [key(phase,128,31,k,t) for k in (f"X{rep+3}",f"A{rep}")]
    meta = list(map(data,keys))
    for f in ("n","rs","tw","spin"):
        require(meta[0][f]==meta[1][f],"different "+f)
    states,env,tags,train = models(meta[0],phase)
    require(meta[0]["tw"]==t and meta[1]["fit"]==tags[1] and set(keys).isdisjoint(train),
            "incorrect twist, fit or fit/test split")
    seed = 47100000+1000*rep+100*(phase=="C")+10*t
    streams = [d["seed"]+j for d in meta for j in ((0,5000000,7100000) if phase=="C" else (0,))]
    require(len(set(streams))==len(streams) and set(streams).isdisjoint(range(seed,seed+6)),
            "duplicate seed")
    label = f"three{phase}{rep}t1{t}p{per}"
    cfg = dict(phase=phase,rep=rep,tw=t,per=per,keys=keys,seed=seed,streams=streams,
               hashes={k:digest(k) for k in tags+keys},
               inputs=[Path("work/day",k+".npz").stat().st_mtime_ns for k in keys],
               code=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    cfg["bridgeSHA256"]=hashlib.sha256(Path(br.__file__).read_bytes()).hexdigest()
    path = OUT/(label+".json")
    if reuse and path.exists():
        old = json.loads(path.read_text())
        require(old["cfg"]==cfg,"saved run differs, omit --reuse")
        return old
    parts,records = [],[]
    for i,k in enumerate(keys):
        now = time.monotonic()
        x,y,info = br.read_bank(k,meta[i],states[i],per,seed+i,True,mala=rep==2)
        rows,checks = collect(states,env,i,x,y,seed+i,chunk)
        info.update(checks=checks,seconds=time.monotonic()-now)
        print(k,round(info["seconds"],2),"s",flush=True)
        parts.append(rows)
        records.append(info)
        del x,y
    result = summarize(parts)
    result.update(label=label,cfg=cfg,sources=records,seconds=time.monotonic()-begin,
                  peakKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    independent([result])
    save(label,result)
    return result


def independent(records):
    paths,streams = [],[]
    for r in records:
        for info in r["sources"]:
            paths.extend(info["chainIDs"])
        seed = r["cfg"]["seed"]
        streams.extend([*r["cfg"]["streams"], *range(seed,seed+6)])
    require(len(set(paths))==len(paths) and len(set(streams))==len(streams),
            "repeated path or seed among pooled jobs")


def group(records):
    n = len(records)
    def cov(k):
        return sum(np.asarray(r[k]) for r in records)/n**2
    return dict(jobs=[r["label"] for r in records],
                stats={k:combine([(1/n,r["stats"][k]) for r in records]) for k in NAMES},
                gains=GAINS,gainCov=cov("gainCov"),energies=ENERGIES,energyCov=cov("energyCov"),
                flags={r["label"]:r["flags"] for r in records if r["flags"]})


def test():
    old = br.selftest()
    # K=1 on a circle. Uniform Cross, positive multiplier 1+a cos(x).
    # Use one chain of negative weights independent of x in each source.
    a = .35
    theta = 2*np.pi*np.arange(32)/32
    f = 1+a*np.cos(theta)
    rows = []
    for n in (6,8):
        z = np.zeros((n,32,16))
        for i in (0,7):
            z[...,i+W] = z[...,i+L] = z[...,i+R] = 1.
            z[0,:,i+W] = -.1
            z[0,:,i+L] = -1.
        z[...,14] = 400+np.log(f)
        z[...,15] = (a*np.sin(theta)/f)**2
        rows.append(z)
    price = a*a/(2+a*a)
    ans = estimate(rows)
    np.testing.assert_allclose(ans[IDX],[0.,-price,price],atol=1e-13,rtol=0.)
    rng = np.random.default_rng(47199511)
    for z in rows:
        for i in (0,7):
            z[...,i+LOG] = rng.normal(size=z.shape[:2])*.4
            z[...,i+E] = rng.normal(size=z.shape[:2])
    stats = summarize(rows)
    ref = br.summarize([z[...,:14].reshape(*z.shape[:2],2,7) for z in rows])
    np.testing.assert_allclose(stats["covariance"],ref["covariance"],atol=1.e-12)
    for k in br.NAMES:
        for field in ("value","lagSE","start","time"):
            np.testing.assert_allclose(stats["stats"][k][field],ref["stats"][k][field],atol=1e-12)
    for v in [stats["gainCov"],*stats["blockGainCov"].values()]:
        np.testing.assert_allclose(v@[1,-1,-1],0.,atol=1e-12)
    # Directional derivative transferring mass between two source-A chains.
    _,inf,_ = estimate(rows,True)
    def change(delta):
        # Each draw weight enters its signed numerator and denominator. For
        # BAR the change is also needed in the source posterior average.
        d = [z[...,7+LOG]-z[...,LOG] for z in rows]
        weights = [np.ones_like(v) for v in d]
        weights[0][0] += delta
        weights[0][1] -= delta
        def avg(vals):
            return mixture([v*w for v,w in zip(vals,weights)])
        root = br.brentq(lambda r: avg([expit(v-r) for v in d])-.5,-20,20)
        w = [expit(root-v)*z[...,W]*np.exp(2*(z[...,14]-400)) for v,z in zip(d,rows)]
        return avg([u*(z[...,E]+z[...,15]) for u,z in zip(w,rows)])/avg(w)
    expected = (inf[0][0,:,-3]-inf[0][1,:,-3]).mean()/(2*len(rows[0]))
    derivative = (change(1.e-5)-change(-1.e-5))/2.e-5
    np.testing.assert_allclose(derivative,expected,rtol=0.,atol=1.e-9)
    return dict(bridge=old,circleExpected=price,circleGains=ans[IDX],gainCov=stats["gainCov"],
                ampDerivative=derivative,ampInfluence=expected)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rep",type=int,choices=(0,1,2),nargs="+",default=[0])
    ap.add_argument("--phase",choices=("G","C"))
    ap.add_argument("--tw",type=int,choices=(0,1))
    ap.add_argument("--per",type=int,default=8192)
    ap.add_argument("--chunk",type=int,default=128)
    ap.add_argument("--reuse",action="store_true")
    ap.add_argument("--test",action="store_true")
    args = ap.parse_args()
    if args.test:
        save("threeCheck",test())
        print("threeCheck passed")
        return
    require(len(set(args.rep))==len(args.rep) and args.chunk>0,"duplicate replicates or bad chunk")
    twists = [args.tw] if args.tw is not None else [0,1]
    for phase in (args.phase or "GC"):
        jobs = {(r,t):run(phase,r,t,args.per,args.chunk,args.reuse)
                for r in args.rep for t in twists}
        independent(jobs.values())
        result = dict(pooled=group(list(jobs.values())),
                      byTwist={str(t):group([jobs[r,t] for r in args.rep]) for t in twists},
                      byRep={str(r):group([jobs[r,t] for t in twists]) for r in args.rep})
        label = f"threePool{phase}r{''.join(map(str,args.rep))}t{''.join(map(str,twists))}p{args.per}"
        save(label,result)
        print(label,{k:result["pooled"]["stats"][k]["value"] for k in GAINS},
              result["pooled"]["flags"],flush=True)


if __name__=="__main__":
    main()
