"""Gradient-guided signed translation projection on the Cross crystal at 128/31."""
import argparse
import json
from pathlib import Path
import resource
import time

import numpy as np

from bounded import MASS, integrate
from bridge import shifts, log_gaussian
from direct import digest, CROSS
from order import geometry
from plane import Plane, State
from stats31 import ratio_rows, summarize, combine
from umbrella import q, sample
from uncertainty import _motion

N = 128
RS = 31
FIT = "guide31CCross"
C = 3.*N
CENTER = -30956.
OUT = Path("motion/data")
WORK = Path("work/motion")
FIELDS = ("weight","E","T","B","old","pinWeight","pinE","pinT","pinB",
          "pinQ","leftQ","midQ","rightQ","anchor","rawOld","Bragg","conditionalVariance")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def write(name, obj):
    OUT.mkdir(exist_ok=True)
    path = OUT/(name+".json")
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj, allow_nan=False, indent=1, default=lambda v:v.tolist())+"\n")
    tmp.replace(path)


class Crystal(Plane):
    def guarded(self, rng, chains):
        # Match the original broad/even and narrow/odd crystal starts.
        rows = np.empty((chains,self.n,2))
        left = np.arange(chains)
        self.attempts = np.zeros(chains,dtype=int)
        for _ in range(256):
            sd = np.where(left%2,.115,.34)
            x = self.site+rng.normal(size=(len(left),self.n,2))*sd[:,None,None]
            z = self.ev(x)
            ok = (abs(z[:,1])==1) & (abs(z[:,5:]).max(1)<13.)
            rows[left[ok]] = x[ok]
            self.attempts[left] += 1
            left = left[~ok]
            if not len(left):
                return rows
        raise ValueError("Could not obtain finite regular crystal starts")


def weights(logs, signs, qs, logg):
    """Inputs in midpoint, left, right order. qs contains q/c for each row."""
    m,l,r = logs
    base = (np.log(MASS)+logg+2*m, np.log((1-MASS)/2)+2*l, np.log((1-MASS)/2)+2*r)
    def denom(v):
        return np.logaddexp(v[0],np.logaddexp(v[1],v[2]))
    old = denom(base)
    guided = denom([v+np.log1p(a) for v,a in zip(base,qs)])
    sign = signs[1]*signs[2]
    raw = sign*np.exp(l+r-old)
    w = sign*np.exp(l+r-guided)
    # Conditional variance of raw/(1+q_anchor/c) at fixed midpoint and shift.
    probs = [np.exp(b+np.log1p(a)-guided) for b,a in zip(base,qs)]
    vals = [raw/(1+a) for a in qs]
    check = sum(p*v for p,v in zip(probs,vals))
    np.testing.assert_allclose(w,check,atol=1e-11,rtol=1e-11)
    var = sum(p*(v-w)**2 for p,v in zip(probs,vals))
    return w,raw,var


def project(s, X, seed):
    """One independent shift per pinned draw. Restore the Fourier score at all anchors."""
    x = X.reshape(-1,N,2)
    anchor,h = shifts(s,len(x),seed)
    star = geometry(N)[1]["Bragg"]
    rows = np.empty((len(x),len(FIELDS)))
    errors = []
    for i in range(0,len(x),256):
        sl = slice(i,i+256)
        z,a,half = x[sl],anchor[sl],h[sl,None,:]/2
        pin = State.ev(s,z,2)
        u = s.basis.ev(z,s.w)
        def restore(v):
            v[:,0] += u[:,0]
            v[:,2] += u[:,1]
            v[:,5:] += u[:,2:]
            require(np.isfinite(v).all() and (abs(v[:,1])==1).all(),
                    "zero or failed determinant needs direct unnormalized derivatives")
            return v

        def point(j):
            pos = z+(j-a)[:,None,None]*half
            v = pin.copy()
            missing = a!=j
            if np.any(missing):
                v[missing] = State.ev(s,pos[missing],int(j!=0))
            restore(v)
            if i==0:
                ref = s.ev(pos[:12],1)
                np.testing.assert_array_equal(ref[:,1],v[:12,1])
                diff = [abs(ref[:,0]-v[:12,0]).max(),
                        (abs(ref[:,5:]-v[:12,5:])/(1+abs(ref[:,5:]))).max()]
                if j!=0:
                    diff.append(abs(s.kinetic(ref)-s.kinetic(v[:12])).max())
                require(max(diff)<1e-5,"common Fourier correction mismatch")
                errors.append(diff)
            return v

        m,l,r = points = [point(j) for j in (0,-1,1)]
        restore(pin)
        qs = [q(v)/C for v in points]
        px = q(pin)/C
        np.testing.assert_allclose(np.choose(a.astype(int)+1,[qs[1],qs[0],qs[2]]),
                                   px,atol=1e-11,rtol=1e-11)
        w,raw,var = weights([v[:,0] for v in points],[v[:,1] for v in points],
                            qs,log_gaussian(s,h[sl]))
        t = .5*(s.kinetic(l)+s.kinetic(r))
        cross = np.einsum("ij,ij->i",l[:,5:],r[:,5:])
        b = t-s.K*cross
        pin_t = s.kinetic(pin)
        pin_b = pin_t-s.K*C*px
        pin_w = 1/(1+px)
        np.testing.assert_allclose(pin_w*pin_b,pin_w*(pin_t+s.K*C)-s.K*C,atol=1e-9,rtol=1e-11)
        power = (abs(np.exp(1j*(z@star.T)).mean(1))**2).mean(1)
        rows[sl] = np.c_[w,t+pin[:,4],t,b,raw*pin_w,pin_w,pin_t+pin[:,4],pin_t,pin_b,
                         px,qs[1],qs[0],qs[2],a,raw,power,var]
        require(abs(w*cross).max()<=C/(1-MASS)+1e-6,"weighted cross bound")
    require(np.isfinite(rows).all() and abs(rows[:,[0,4,14]]).max() <= 1/(1-MASS)+1e-9,
            "nonfinite output or signed weight bound violated")
    return rows.reshape(*X.shape[:2],-1),errors


def audit(s, x, y, seed):
    # Separate replay of the unguided shift denominator and endpoint derivatives.
    t = x.shape[1]
    sel = np.linspace(0,t-1,4,dtype=int)
    z = x[:,sel].reshape(-1,N,2)
    v = s.ev(z,2)
    k = s.kinetic(v)
    direct = np.c_[k+v[:,4],k,k-s.K*q(v),q(v)/C]
    old = y[:,sel,6:10].reshape(-1,4)
    np.testing.assert_allclose(direct,old,atol=1.e-6,rtol=1.e-10)
    dummy = np.zeros((len(z),8))
    dummy[:,1] = v[:,4]
    ref,_ = integrate(s,z,dummy,seed)
    got,_ = project(s,z[None],seed)
    new = got[0][:,[14,1,2,3]]
    np.testing.assert_allclose(new,ref[:,:4],atol=1.e-5,rtol=1.e-9)
    return dict(pinError=abs(direct-old).max(0), boundedError=abs(new-ref[:,:4]).max(0))

def analyze(y):
    w,e,t,b,old,u,pe,pt,pb,px,ql,qm,qr,a,raw,star,var = np.moveaxis(y,2,0)
    tail = np.maximum(ql,qr)>10
    pin_tail = px>10
    terms = {}
    def add(w, **fields):
        terms.update({k:ratio_rows(v,w) for k,v in fields.items()})
    add(w,E=e,T=t,V=e-t,B=b,Bragg=star,coreB=b*(~tail),tailB=b*tail,tailMass=tail)
    add(old,oldE=e,oldT=t,oldB=b,oldTailB=b*tail)
    add(u,pinE=pe,pinT=pt,pinB=pb,pinCoreB=pb*(~pin_tail),pinTailB=pb*pin_tail,
        pinTailMass=pin_tail)
    dw = w-old
    add(np.ones_like(w),normDiff=dw,centerDiff=dw*(e-CENTER),rawBDiff=dw*b,
        rawPinB=u*pb,rawB=w*b,rawCoreB=w*b*(~tail),rawTailB=w*b*tail)
    forms = {k:{k:1.} for k in terms}
    for k in ("E","T","B","tailB"):
        forms["diff"+k[0].upper()+k[1:]] = {k:1.,"old"+k[0].upper()+k[1:]:-1.}
    result = summarize(terms,forms)
    for name in ("B","pinB","rawB"):
        prefix = name[:-1]
        k = prefix+"CoreB" if prefix else "coreB"
        j = prefix+"TailB" if prefix else "tailB"
        values = result["stats"]
        np.testing.assert_allclose(values[name]["value"][0],
                    values[k]["value"][0]+values[j]["value"][0],atol=1.e-8,rtol=0.)
    result["tails"] = dict(endpointCounts=tail.sum(1),pinCounts=pin_tail.sum(1),
             anchorCounts=[(a==i).sum() for i in (0,-1,1)],
             qOverC=np.quantile(np.stack((px,ql,qm,qr)),[.5,.99,.999,1.],axis=(1,2)),
             maxAbsWeightedCrossK=abs(w*(t-b)).max(),
             maxAbsOldWeightedCrossK=abs(old*(t-b)).max(),
             conditionalVarW=var.mean(),conditionalVarRawB=(var*b*b).mean())
    return result


def settings(args,rep,tw):
    seed = 46200000+100*rep+10*tw
    require(0<=rep<1000 and tw in (0,1),"invalid repetition or twist")
    return dict(fit=FIT,sha=CROSS["C"],n=N,rs=RS,rep=rep,tw=tw,c=C,
                seed=seed,shiftSeed=seed+1,auditSeed=seed+2,step=args.step,
                count=args.count,chains=args.chains,burn=args.burn,steps=args.steps)


def run(cfg):
    name = "cgCross"+str(cfg["rep"])+"t1"+str(cfg["tw"])
    path = WORK/(name+".npz")
    status = OUT/(name+".json")
    if status.exists():
        r = json.loads(status.read_text())
        require(r["cfg"]==cfg,"saved configuration differs, choose a fresh rep")
        if r["status"]=="complete":
            require(path.exists(),"missing archived coordinates")
            return r
        raise ValueError(name+" incomplete or failed, preserve it and choose a fresh rep")
    require(not path.exists(),"output bank already exists")
    start = time.monotonic()
    def meta(state):
        return dict(cfg=cfg,key=name,status=state,evidence="research only",
                    seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss)
    write(name,meta("started"))
    try:
        s = Crystal(N,cfg["tw"],"polar",FIT,rs=RS)
        require(not s.domain and s.elastic is None and s.p[101]==cfg["tw"] and s.p[104]==1,
                "expected polarized primitive Cross crystal")
        x,rev,accept = sample(s,**{k:cfg[k] for k in ("seed","c","count","burn","chains","steps","step")})
        draw = time.monotonic()-start
        print(name,"draw",round(draw,2),accept.mean(1),"reverse",rev,flush=True)
        require(rev < 1e-6 and x.dtype==np.float64,"reversibility or precision")
        y,errors = project(s,x,cfg["shiftSeed"])
        projection = time.monotonic()-start-draw
        tmp = path.with_suffix(".tmp")
        with tmp.open("wb") as f:
            np.savez(f,x=x,rows=y,fields=FIELDS)
        tmp.replace(path)
        motion = _motion(x,name)
        checks = audit(s,x,y,cfg["auditSeed"])
        r = analyze(y)
        r.update(meta("complete"),draw=draw,projection=projection,accept=accept,
                 rev=rev,attempts=s.attempts,motion=motion,errors=errors,
                 checks=checks,fields=FIELDS)
        r["flags"] = []
        if motion["minFrequency"]<=.3:
            r["flags"].append("low motion")
        for k,d in r["stats"].items():
            d["ESSperSecond"] = y.shape[0]*y.shape[1]/(d["tau"]*r["seconds"])
            if k in ("B","pinB","diffB","diffE","normDiff","centerDiff","rawBDiff","E"):
                for field in (("start","time") if k=="E" else ("value","start","time")):
                    a,b = d[field]
                    if abs(a)>max(1e-8,3*b):
                        r["flags"].append(k+"/"+field)
        if r["weights"]["E"]["ESS"]<.1 or r["weights"]["E"]["sign"]<.2:
            r["flags"].append("signed conditioning")
        write(name,r)
        print(name,"E B pinB tailB",*[np.round(r["stats"][k]["value"],4)
             for k in ("E","B","pinB","tailB")],r["flags"],flush=True)
        return r
    except Exception as exc:
        write(name,dict(meta("failed"),error=repr(exc)))
        raise


def report(results):
    keys = [(d["cfg"]["rep"],d["cfg"]["tw"]) for d in results]
    reps = sorted({i for i,t in keys})
    twists = sorted({t for i,t in keys})
    require(len(set(keys))==len(results)==len(reps)*len(twists),"incomplete panel")
    seeds = [a["cfg"][k] for a in results for k in ("seed","shiftSeed","auditSeed")]
    ids = [h for a in results for h in a["motion"]["chainIDs"]]
    require(len(set(ids))==len(ids) and len(set(seeds))==len(seeds),"reused chain or seed")
    def group(jobs):
        return {k:combine([(1/len(jobs),v["stats"][k]) for v in jobs]) for k in jobs[0]["stats"]}
    pooled = group(results)
    out = dict(all=pooled,
               twists={str(t+10):group([v for v in results if v["cfg"]["tw"]==t]) for t in twists},
               batches={str(i):group([v for v in results if v["cfg"]["rep"]==i]) for i in reps},
               jobs=[v["key"] for v in results],flags={v["key"]:v["flags"] for v in results},
               totalSeconds=sum(v["seconds"] for v in results),
               peakKiB=max(v["peakKiB"] for v in results),evidence="research only")
    name = "crystalGuide"+"_".join(map(str,reps))
    if len(twists)==1:
        name += "t1"+str(twists[0])
    write(name,out)
    print(name,*(np.round(pooled[k]["value"],5) for k in ("E","B","pinB","diffB","tailB")))

def toy():
    # A common translation-invariant envelope has a nonzero score in u.
    # The projector averages x, so phi=A*sin(u). H=-laplacian+V(u).
    c = 3.
    u,x,h = [(2*np.pi*(np.arange(48)+a)/48).reshape(shape) for a,shape in
             [(.13,(-1,1,1)),(.27,(1,-1,1)),(.413,(1,1,-1))]]
    A = 1+.35*np.cos(2*u)
    Ap,App = -.7*np.sin(2*u),-1.4*np.cos(2*u)
    V = .8*np.cos(2*u)

    def evaluate(y):
        bare = np.sin(u)+1.8*np.sin(2*u)*np.cos(y)
        du = np.cos(u)+3.6*np.cos(2*u)*np.cos(y)
        dx = -1.8*np.sin(2*u)*np.sin(y)
        t = (np.sin(u)+9*np.sin(2*u)*np.cos(y)-2*Ap/A*du)/bare-App/A
        val = A*bare
        gu,gx = A*du+Ap*bare,A*dx
        guide = val**2+(gu**2+gx**2)/c
        return val,t,gu/val,gx/val,guide

    m,l,r = pts = [evaluate(y) for y in (x,x-h/2,x+h/2)]
    g = 1+.55*np.cos(h)
    prior = (MASS*g,(1-MASS)/2,(1-MASS)/2)
    logs = [np.log(abs(z[0])) for z in pts]
    signs = [np.sign(z[0]) for z in pts]
    qs = [(z[2]**2+z[3]**2)/c for z in pts]
    w,raw,var = weights(logs,signs,qs,np.log(g))
    law = sum(a*z[4] for a,z in zip(prior,pts))
    old = sum(a*z[4]*raw/(1+b) for a,z,b in zip(prior,pts,qs))
    signed = l[0]*r[0]
    t = .5*(l[1]+r[1])
    dot = l[2]*r[2]+l[3]*r[3]
    phi = A*np.sin(u)
    dphi = A*np.cos(u)+Ap*np.sin(u)
    exact = (dphi**2+V*phi**2).mean()/(phi**2).mean()
    pin = 1/(1+qs[0])
    check = dict(guideMass=law.mean()-m[4].mean(),
           normalization=(law*w).mean()-(phi**2).mean(),
           densityError=abs(law*w-signed).max(),oldError=abs(old-signed).max(),
           B=(law*w*(t-dot)).mean(),pinB=(m[4]*pin*(m[1]-c*qs[0])).mean(),
           E=(law*w*(t+V)).mean()/(law*w).mean()-exact,
           conditionalVar=abs(sum(a*z[4]*(raw/(1+b)-w)**2
                                  for a,z,b in zip(prior,pts,qs))-law*var).max())
    require(max(map(abs,check.values())) < 2.e-11,"toy identity failure "+str(check))
    require(w.min()<0<w.max() and abs(w*dot).max()<=c/(1-MASS)+1e-9,"toy bound")
    missing = ((m[2]-Ap/A)**2+m[3]**2)/c
    wrong = weights(logs,signs,[missing,*qs[1:]],np.log(g))[0]
    controls = dict(noMidpointScore=abs(law*wrong-signed).max(),
                    noGuideCorrection=abs(law*raw-signed).max(),
                    unsigned=(law*abs(w)).mean()-(phi**2).mean())
    require(min(controls.values())>1e-5,"toy negative controls insensitive")
    return dict(exact=exact,errors=check,negativeControls=controls,
                maxWeightedCross=abs(w*dot).max(),evidence="research only")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--test",action="store_true")
    p.add_argument("--rep",type=int,nargs="+",default=[0])
    p.add_argument("--tw",type=int,choices=(0,1))
    p.add_argument("--count",type=int,default=8192)
    p.add_argument("--chains",type=int,default=12)
    p.add_argument("--step",type=float,default=.092)
    p.add_argument("--steps",type=int,default=6)
    p.add_argument("--burn",type=int,default=1920)
    args = p.parse_args()
    if args.test:
        d = toy()
        write("crystalGuideTest",d)
        print(d)
        return
    require(digest(FIT)==CROSS["C"],"wrong Cross model")
    require(args.count>=16 and args.count%2==0 and args.chains>=6 and args.chains%2==0
            and args.step>0 and args.steps>0 and args.burn>=0,"invalid HMC controls")
    require(len(set(args.rep))==len(args.rep),"duplicate repetition")
    WORK.mkdir(exist_ok=True)
    twists = (0,1) if args.tw is None else (args.tw,)
    report([run(settings(args,i,t)) for i in args.rep for t in twists])


if __name__=="__main__":
    main()

