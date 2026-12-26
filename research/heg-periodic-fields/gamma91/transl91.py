"""Smooth origin fixing and a signed translation stencil for the 91-site Gamma crystal.

Call project(x, cell, pinned, xp) for a single NumPy/JAX configuration.
Call native(s, x, mode) for a batch evaluated by Crystal91. See transl91.md.
"""
import numpy as np


BETA = 1.5
ZERO = .001
SOFT = .012
WIDTH = .068
_TAU = 2*np.pi
_STAR = np.array([[1.,0.],[0.,1.],[1.,1.]])
_HEX = np.array([[0.,0.],[1.,0.],[0.,1.],[-1.,1.],[-1.,0.],[0.,-1.],[1.,-1.]])


def _rule(cell, xp, rings, width):
    if rings not in (0, 1) or width <= 0:
        raise ValueError("expected rings 0 or 1 and positive static width")
    if rings == 0:
        return xp.zeros((1,2)), xp.zeros(1)
    # Isotropic Gaussian cubature through degree five. Undo the Gaussian
    # density since the translation measure is flat. Normalize the scale.
    w = np.array([.5]+[np.exp(2)/12]*6)
    return xp.asarray(_HEX) @ cell * (2*width/xp.linalg.norm(cell[0])), xp.asarray(np.log(w/w.sum()))


def origin(x, cell, xp=np):
    """Anchor modulo the primitive cell, gate log and active mask, single point."""
    cell = xp.asarray(cell)
    q = _TAU * (xp.linalg.inv(cell) @ xp.asarray(_STAR).T)
    phase = x @ q
    u = xp.mean(xp.cos(phase),axis=0)
    v = xp.mean(xp.sin(phase),axis=0)
    # Composite phase r_i = rho_i + beta rho_3 conj(rho_other).
    re = u[:2]+BETA*(u[2]*u[1::-1]+v[2]*v[1::-1])
    im = v[:2]+BETA*(v[2]*u[1::-1]-u[2]*v[1::-1])
    r = re*re+im*im-ZERO**2
    active = xp.all(r>0.)
    # Guard both arguments of atan2 and the denominator before evaluation.
    phi = xp.arctan2(xp.where(active,im,0.),xp.where(active,re,1.))
    gate = -xp.sum((SOFT**2/xp.where(active,r,1.))**4)
    return (phi/_TAU) @ cell, xp.where(active,gate,-xp.inf), active


def project(x, cell, pinned, xp=np, rings=0, width=WIDTH):
    """One (91,2) scaled point. pinned(y) and return value are (sign, logabs)."""
    cell = xp.asarray(cell)
    theta, gate, active = origin(x,cell,xp)
    y = x-theta
    if rings == 0:
        sign, log = pinned(y)
    else:
        offsets, lw = _rule(cell,xp,rings,width)
        if xp is np:
            parts = [pinned(y+off) for off in offsets]
            signs, logs = map(np.asarray, zip(*parts))
        else:
            from jax import vmap
            signs, logs = vmap(pinned)(y[None]+offsets[:,None,:])
        logs = logs+lw
        peak = xp.max(logs)
        shift = xp.where(xp.isfinite(peak),peak,0.)
        total = xp.sum(signs*xp.exp(logs-shift))
        sign = xp.sign(total)
        log = shift+xp.log(xp.where(total!=0,xp.abs(total),1.))
    valid = active & (sign!=0)
    return xp.where(valid,sign,0.), xp.where(valid,log+gate,-xp.inf)


def anchor_jet(x, cell):
    """Batch (B,N,2). Return theta, D theta, Delta theta and the log-gate jet."""
    n = x.shape[1]
    q = _TAU * (_STAR @ np.linalg.inv(cell).T)
    wave = np.exp(1j*(x @ q.T))/n
    u = wave.sum(1)
    d = (1j*wave.transpose(0,2,1)[...,None]*q[None,:,None,:]).reshape(len(x),3,2*n)
    h = -u*(q*q).sum(1)
    # Differentiation along the original 2N real coordinates.
    v,f,k = [z[:,1::-1].conj() for z in (u,d,h)]
    z = u[:,:2]+BETA*u[:,2:]*v
    dz = d[:,:2]+BETA*(d[:,2:]*v[...,None]+u[:,2:,None]*f)
    hz = h[:,:2]+BETA*(h[:,2:]*v+u[:,2:]*k+2*(d[:,2:]*f).sum(-1))
    r = z.real**2+z.imag**2-ZERO**2
    ok = (r>0).all(1)
    # Use harmless local placeholders for dead points. They are excluded later.
    z = np.where(ok[:,None],z,1.+0j)
    r = np.where(ok[:,None],r,1.)
    qlog = dz/z[...,None]
    theta = (np.angle(z)/_TAU) @ cell
    J = np.einsum('bik,ij->bjk',qlog.imag,cell/_TAU)
    lap = (hz/z-(qlog*qlog).sum(-1)).imag @ (cell/_TAU)
    dr = 2*(z.conj()[...,None]*dz).real
    hr = 2*((z.conj()*hz).real+np.square(abs(dz)).sum(-1))
    w = (SOFT**2/r)**4
    gate = np.where(ok,-w.sum(1),-np.inf)
    dg = np.sum((4*w/r)[...,None]*dr,axis=1)
    hg = np.sum((4*w/r)*(hr-5*(dr*dr).sum(-1)/r),axis=1)
    return theta,J,lap,gate,dg,hg


def _response(raw, y, z, eps):
    """(H psi / psi) U from translated *amplitude* gradients, not log Hessians."""
    hv = np.empty((len(y),2,y.shape[1]*2))
    def shifted(off):
        v = raw(y+off,0)
        return (v[:,1]*z[:,1]*np.exp(v[:,0]-z[:,0]))[:,None]*v[:,5:]
    for i, step in enumerate(np.eye(2)*eps):
        hv[:,i] = (shifted(step)-shifted(-step))/(2*eps)
    return hv


def _sumgrad(g):
    return g.reshape(*g.shape[:-1],-1,2).sum(-2)


def _native(s, x, mode, rings, width, eps, common=True):
    """x must be a batch. The core omits the common Fourier block."""
    if s.n!=91 or mode not in (0,1,2) or eps<=0:
        raise ValueError("need Crystal91, mode 0,1,2 and positive difference step")
    def raw(y,m):
        return s.ev_native(y,m)
    theta,J,lap,gate,dg,hg = anchor_jet(x,s.cell)
    offsets,lw = _rule(s.cell,np,rings,width)
    gram = J @ J.transpose(0,2,1)
    fields, grads, traces = [],[],[]
    for i,off in enumerate(offsets):
        y = x-theta[:,None,:]+off
        z = raw(y,mode if i==0 else min(mode,1))
        if not np.all(abs(z[:,1])==1):
            raise FloatingPointError("native derivative at singular stencil endpoint")
        g = z[:,5:]
        ug = _sumgrad(g)
        grads.append(g-np.einsum('bi,bik->bk',ug,J))
        if mode:
            h = _response(raw,y,z,eps)
            traces.append(z[:,2]+(g*g).sum(1)-2*(J*h).sum((1,2))+
                          (gram*_sumgrad(h)).sum((1,2))-(ug*lap).sum(1))
        fields.append(z)
    out = fields[0].copy()
    a = np.stack([z[:,0] for z in fields])+lw[:,None]
    peak = a.max(0)
    w = np.stack([z[:,1] for z in fields])*np.exp(a-peak)
    norm = w.sum(0)
    active = np.isfinite(gate) & (norm!=0)
    ratio = w / np.where(active,norm,1.)
    g = np.einsum('sb,sbk->bk',ratio,np.stack(grads))
    out[:,0] = np.where(active,peak+np.log(np.where(active,abs(norm),1.))+gate,-np.inf)
    out[:,1] = np.where(active,np.sign(norm),0.)
    out[:,5:] = g+dg
    out[:,2] = (ratio*np.stack(traces)).sum(0)-(g*g).sum(1)+hg if mode else 0.
    if common and np.any(s.w):
        u = s.basis.ev(x,s.w)
        out[:,0] += u[:,0]
        out[:,5:] += u[:,2:]
        if mode:
            out[:,2] += u[:,1]
    out[~active,5:] = 0.
    out[~active,2] = 0.
    if not (np.isfinite(out[:,1:]).all() and np.isfinite(out[active,0]).all()):
        raise FloatingPointError("invalid translated derivatives")
    out[:,3] = abs(norm)/abs(w).sum(0)
    return out,theta,out[:,3]


def native(s, x, mode=0, rings=0, width=WIDTH, eps=2.e-5):
    """Crystal91.ev-compatible batch. Mode 1 adds the log trace, 2 the potential."""
    x = np.asarray(x,dtype=float).reshape(-1,91,2)
    return _native(s,x,mode,rings,width,eps)[0]



def _proposal(s,m,extra,rng):
    # Wrapped mixture relative to primitive Haar measure. Keep an exactly flat tail.
    sigma = 1/np.sqrt(s.n*s.p[0])
    inv = np.linalg.inv(s.cell)
    if 3.5/np.linalg.norm(inv,2) < 10*sigma:
        raise ValueError("increase Gaussian image range")
    f = (rng.normal(size=(m,extra,2))*sigma) @ inv
    f -= np.rint(f)
    uniform = rng.random((m,extra))<.03
    f[uniform] = rng.uniform(-.5,.5,(uniform.sum(),2))
    return f@s.cell,sigma


def _log_density(s,t,sigma):
    y = t - np.rint(t@np.linalg.inv(s.cell))@s.cell
    area = np.linalg.det(s.cell)
    g = np.zeros(y.shape[:-1])
    for i in range(-3,4):
        for j in range(-3,4):
            a = y+i*s.cell[0]+j*s.cell[1]
            g += np.exp(-.5*(a*a).sum(-1)/sigma**2)
    return np.log(.03+.97*area/(_TAU*sigma**2)*g)


def reweight(s,x,seed,rings=0,width=WIDTH,extra=4,eps=2.e-5,chunk=128):
    """Pinned x (...,91,2) to rows (...,8) = w,E,T,B,CM,cancellation,ESS_of_orbit,gate."""
    x = np.asarray(x,dtype=float)
    if x.shape[-2:]!=(91,2) or extra<1 or chunk<=0:
        raise ValueError("need batch (...,91,2), >=1 extra proposal and positive chunk")
    shape = x.shape[:-2]
    x = x.reshape(-1,91,2)
    rows = np.empty((len(x),8))
    rng = np.random.Generator(np.random.Philox(seed))
    offsets,sigma = _proposal(s,len(x),extra,rng)
    for start in range(0,len(x),chunk):
        cut = slice(start,start+chunk)
        z = x[cut]
        out,theta,cancel = _native(s,z,2,rings,width,eps,common=False)
        # Displacement 0 came from pinned HMC. The others are independent
        # draws from g, conditionally on the invariant relative coordinates.
        shifts = np.concatenate((theta[:,None],offsets[cut]),1)
        center = z-theta[:,None]
        logs = [s.ev_native(z)[:,0]]
        for i in range(extra):
            logs.append(s.ev_native(center+offsets[cut,i,None,:])[:,0])
        ratios = 2*np.stack(logs,1)-_log_density(s,shifts,sigma)
        den = np.logaddexp.reduce(ratios,axis=1)
        weight = (extra+1)*np.exp(2*out[:,0]-den)
        neff = 1/np.exp(2*(ratios-den[:,None])).sum(1)
        if np.any(s.w):
            u = s.basis.ev(z,s.w)
            out[:,2] += u[:,1]
            out[:,5:] += u[:,2:]
        t = s.kinetic(out)
        b = t-s.K*(out[:,5:]**2).sum(1)
        cm = s.K/s.n*(_sumgrad(out[:,5:])**2).sum(1)
        rows[cut] = np.c_[weight,t+out[:,4],t,b,cm,cancel,neff,out[:,1]==0]
    if not np.isfinite(rows).all() or not rows[:,0].sum()>0:
        raise FloatingPointError("invalid translated importance rows")
    return rows.reshape(*shape,8)


def checks(s,x,rings,width):
    """Fixed-position checks. Includes branch crossing, vanishing star and a cusp scan."""
    x = x.reshape(-1,91,2)[:3]
    def val(y):
        z = s.ev(y)
        return z[0,1],z[0,0]
    def ev(y,eps=2.e-5):
        return native(s,y,2,rings,width,eps)
    z = ev(x)
    u = ev(x,1.e-5)
    log = np.asarray([project(y,s.cell,val,np,rings,width) for y in x])
    np.testing.assert_array_equal(log[:,0],z[:,1])
    np.testing.assert_allclose(log[:,1],z[:,0],atol=1.e-8,rtol=0.)
    grad = z[:,5:].reshape(-1,91,2)
    cm = abs(grad.sum(1)).max()
    if cm>1.e-6:
        raise AssertionError("nonzero total gradient")
    trace = abs(s.kinetic(z)-s.kinetic(u)).max()
    if trace>1.e-3:
        raise AssertionError(("directional step check",trace))
    center = x-anchor_jet(x,s.cell)[0][:,None]
    # Require the atan2 branch to agree from both sides, after arbitrary
    # translations, odd permutations and individual supercell wraps.
    errs = []
    for k in range(7):
        v = x.copy()
        if k==0:
            v += [.414,-.291]
        elif k==1:
            v[:,[3,6]] = v[:,[6,3]]
        elif k==2:
            v[:,2] += s.L[0]
            v[:,7] -= s.L[1]
        else:
            v = center + (.5+(-1.)**k*1.e-7)*s.cell[(k-3)//2]
        a = ev(v)
        np.testing.assert_array_equal(z[:,1]*(-1 if k==1 else 1),a[:,1])
        g = a[:,5:].reshape(-1,91,2)
        if k==1:
            g[:,[3,6]] = g[:,[6,3]]
        errs.append([abs(a[:,0]-z[:,0]).max(),abs(g-grad).max(),
                     abs(s.kinetic(a)-s.kinetic(z)).max(),abs(a[:,4]-z[:,4]).max()])
    worst = np.max(errs,axis=0)
    if np.any(worst>[1.e-7,1.e-6,1.e-3,1.e-6]):
        raise AssertionError(("invariance",worst))
    # The reciprocal amplitudes of these equally spaced phases are zero.
    weak = (np.arange(91)[:,None]*np.array([[1.,3.]])/91)@s.cell
    for hop in ([0.,0.],[.137,-.572]):
        sign,lg = project(weak+hop,s.cell,lambda y:(1.,0.),np,rings,width)
        if sign!=0 or lg!=-np.inf:
            raise AssertionError("weak-star guard")
    # Opposite displacements of a close same-spin pair. The odd amplitude
    # divided by distance must approach a finite value with slope rs/3.
    pair = x[0].copy()
    q = (pair[1:]-pair[0]) @ s.inv
    q = (q-np.rint(q))@s.L
    j = np.argmin((q*q).sum(1))
    mid = pair[0]+q[j]/2
    unit = q[j]/np.linalg.norm(q[j])
    r = .002*2.**(-np.arange(7))
    v = np.repeat(pair[None],len(r),axis=0)
    v[:,0] = mid-r[:,None]*unit/2
    v[:,j+1] = mid+r[:,None]*unit/2
    y = native(s,v,0,rings,width)
    slopes = np.diff(y[:,0]-np.log(r))/np.diff(r)
    limit = 2*slopes[-1]-slopes[-2]
    if not np.all(np.isfinite(slopes)):
        raise AssertionError("singular pair scan")
    return dict(maxError=worst,maxCMGradient=cm,maxHalfStepKinetic=trace,
                maxLogError=abs(log[:,1]-z[:,0]).max(),cuspRadius=r,cuspSign=y[:,1],
                cuspSecants=slopes,cuspResidual=limit-s.rs/3)


def measure(args):
    import hashlib
    import resource
    import time
    from sample91 import dump, sha
    from crystal91 import Crystal91
    from plane import data
    from stats31 import ratio_rows,summarize
    from shift91 import project as haar
    key = args.key
    start = time.monotonic()
    d = data(key)
    if not d["valid"] or d["name"]!=key or d["modelSHA256"]!=sha(d["fit"]):
        raise ValueError("stale pin or invalid metadata")
    s = Crystal91(d["fit"])
    np.testing.assert_array_equal(s.p,d["p"])
    with np.load("work/day/"+key+".npz",allow_pickle=False) as bank:
        x,y = bank["x"],bank["rows"]
    m,t = x.shape[:2]
    ids = [hashlib.sha256(np.ascontiguousarray(a)).hexdigest() for a in x]
    if (m,t)!=(d["chainCount"],d["count"]) or ids!=d["chainIDs"] or len(set(ids))!=m:
        raise ValueError("bad bank or chain identities")
    per = args.per or t
    if per<16 or per%2 or per>t or len(set(args.rings))!=len(args.rings):
        raise ValueError("need even per>=16 within bank and distinct rules")
    seed = args.seed if args.seed is not None else d["seed"]+8300000
    if per<t:
        offset = np.random.default_rng(seed+1).random((m,1))
        index = (np.arange(m)[:,None],((np.arange(per)+offset)*t/per).astype(int))
        x,y = x[index],y[index]
    width = args.width or 1/np.sqrt(s.n*s.p[0])
    items = {"pin":ratio_rows(y[:,:,1],y[:,:,0])}
    forms,extra,tests = {},{},{}
    if args.haar:
        z = haar(s,x.reshape(-1,91,2),(y[:,:,1]-y[:,:,2]).ravel(),seed+2,0)
        z = z.reshape(m,per,5)
        for i,k in enumerate(("haar","haarT","haarB","haarCM"),1):
            items[k] = ratio_rows(z[:,:,i],z[:,:,0])
        forms["haarGain"] = {"pin":1,"haar":-1}
    for rings in args.rings:
        tic = time.monotonic()
        name = "r"+str(rings)
        if args.test:
            tests[name] = checks(s,x[:,0],rings,width)
        a = reweight(s,x,seed,rings,width,args.extra,chunk=args.chunk)
        w,e,t0,b,cm,cancel,neff,dead = a.transpose(2,0,1)
        np.testing.assert_allclose(e-t0,y[:,:,1]-y[:,:,2],atol=1.e-6,rtol=0.)
        for k,v in dict(E=e,T=t0,B=b,CM=cm,Bragg=y[:,:,7]).items():
            items[name+k] = ratio_rows(v,w)
        forms[name+"Gain"] = {"pin":1,name+"E":-1}
        if args.haar:
            forms[name+"MinusHaar"] = {name+"E":1,"haar":-1}
        extra[name] = dict(seconds=time.monotonic()-tic,
                           cancelQuantiles=np.quantile(cancel,[0,.001,.01,.5]),
                           auxESS=np.quantile(neff,[0,.1,.5,1]),
                           relativeWeightQuantiles=np.quantile(w/w.mean(),[.5,.99,.999,1]),
                           zeroCount=int(dead.sum()),localEnergyVariance=np.average((e-np.average(e,weights=w))**2,weights=w))
    if 0 in args.rings and 1 in args.rings:
        forms["sevenGain"] = {"r0E":1,"r1E":-1}
    result = summarize(items,{**{k:{k:1} for k in items},**forms})
    result.update(key=key,fit=s.fit,sha=d["modelSHA256"],seed=seed,per=per,
                  width=width,rings=args.rings,extra=args.extra,diagnostics=extra,tests=tests,
                  seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss)
    label = f"transl{key}r{''.join(map(str,args.rings))}p{per}a{args.extra}s{seed}"
    if args.width:
        label += f"w{width}"
    if args.haar:
        label += "H"
    dump(label,result)
    print(label,{k:np.round(v["value"],5) for k,v in result["stats"].items()
                 if k in forms or k in ("r0E","r1E","r0B","r1B","haar","pin")},
          round(result["seconds"],2),result["peakKiB"],flush=True)


if __name__=="__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("key",help="sample91 pinned bank key")
    ap.add_argument("--per",type=int)
    ap.add_argument("--rings",type=int,nargs="+",choices=(0,1),default=[0,1])
    ap.add_argument("--width",type=float,help="scaled length, defaults to 1/sqrt(N p[0])")
    ap.add_argument("--seed",type=int)
    ap.add_argument("--extra",type=int,default=4)
    ap.add_argument("--chunk",type=int,default=128)
    ap.add_argument("--test",action="store_true")
    ap.add_argument("--haar",action="store_true")
    measure(ap.parse_args())

