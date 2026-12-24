"""One joint update using both twists. Pinned kinetic metric and direct held-out tests."""
import resource
import time
import sys
from joint2 import SCALAR, NODE, trial, envelope, State, deriv, row, gram
from plane import bank, np, data, out


def column(s, x, i):
    if i in NODE:
        return deriv(s,x,i)
    assert i in range(73,81)
    indices = [i,i+8]
    p = s.p[indices].copy()
    assert p[0]==p[1]
    h = 1.e-6
    try:
        s.p[indices] = p+h
        a = State.ev(s,x)
        s.p[indices] = p-h
        b = State.ev(s,x)
    finally:
        s.p[indices] = p
    assert np.array_equal(a[:,1],b[:,1])
    return (row(a)-row(b))/(2*h)


def collect(name, stride=4, poly=True):
    d = data(name)
    s, a = [f(d,d["fit"]) for f in (trial,envelope)]
    assert d["valid"] and d["p"] == s.p.tolist()
    assert min(d["changes"]) > .35*d["count"]
    assert s.spin in ("gasP","polar") and s.elastic is None and not s.domain
    X,Y = bank("day/"+name)
    x = X[:,::stride].reshape(-1,s.n,2)
    e = Y[:,::stride,4]
    z = s.ev(x[:8],2)
    np.testing.assert_allclose(s.kinetic(z)+z[:,4],e.ravel()[:8],atol=1e-6,rtol=0.)
    idx = NODE[1:] if s.spin=="gasP" else NODE.copy()
    if poly:
        idx += [73,75,77,79]
    nf = len(s.w)
    ns = nf + len(SCALAR)
    size = ns + len(idx)
    G = np.zeros((size,size))
    V = np.empty((len(x),size))
    chunk = 56 if s.n==128 else 128
    start = time.monotonic()
    for j in range(0,len(x),chunk):
        z = x[j:j+chunk]
        v = np.empty((len(z),size,1+2*s.n))
        f = s.basis.ev(z)
        v[:,:nf,0] = f[:,:,0]
        v[:,:nf,1:] = f[:,:,2:]
        for k,i in enumerate(SCALAR):
            v[:,nf+k] = deriv(a,z,i)
        for k,i in enumerate(idx):
            v[:,ns+k] = column(s,z,i)
        V[j:j+len(z)] = v[:,:,0]
        G += gram(v[:,:,1:])
        if j==0:
            base = row(s.ev(z))
            step = np.random.default_rng(3921).normal(size=len(SCALAR))*1e-6
            orig = s.p.copy()
            s.p[SCALAR] += step
            diff = row(s.ev(z))-base
            s.p[:] = orig
            err = abs(diff-np.einsum("j,ijk->ik",step,v[:,nf:ns])).max()
            assert err < 2e-5,err
            print("batch",name,len(z),len(x),time.monotonic()-start,flush=True)
    G *= s.K/len(x)
    V -= V.mean(0)
    C = (V.reshape(*e.shape,size).transpose(0,2,1) @
         (e-e.mean())[:,:,None])[:,:,0]/e.shape[1]
    return dict(nf=nf, ns=ns, idx=idx, G=G, C=C, V=V, err=err,
                seconds=time.monotonic()-start)


def solve(g, ns, b, ridge):
    scale = np.sqrt(g.diagonal()+1.e-16)
    r = g/np.outer(scale,scale) + np.eye(len(g))*ridge
    h = b/scale[:,None]
    A, B = r[:ns,:ns],r[:ns,ns:]
    tmp = np.linalg.solve(A,np.c_[h[:ns],B])
    z, y = -tmp[:,:h.shape[1]],tmp[:,h.shape[1]:]
    u = -np.linalg.solve(r[ns:,ns:]-B.T@y,h[ns:]+B.T@z)
    return np.vstack([z-y@u,u])/scale[:,None]


def train(tag, keys, stride=4, ridge=.14, rate=.68, limit=.225, poly=True):
    start = time.monotonic()
    d,e = map(data,keys)
    assert d["fit"]==e["fit"] and (d["tw"],e["tw"])==(0,1)
    assert d["seed"]!=e["seed"] and d["chainCount"]==e["chainCount"]
    model = data(d["fit"])
    results = [collect(k,stride,poly) for k in keys]
    v = results[0]
    nf,ns,idx = (v[k] for k in ("nf","ns","idx"))
    assert results[1]["idx"]==idx
    G = np.mean([v["G"] for v in results],axis=0)
    C = np.stack([v["C"] for v in results])
    b = C.mean((0,1))
    V = np.vstack([v["V"] for v in results])
    # Estimate excess predicted gain from noisy forces, conditional on the metric.
    noise = (C-C.mean(1,keepdims=True)).reshape(-1,len(b))
    steps = solve(G,ns,np.c_[b,noise.T],ridge)
    step = steps[:,0]
    fac = min(rate,limit/(np.std(V@step)+1e-20))
    # Keep offsets and the localization width bounded relative to their parent.
    p = np.array(model["params"])
    for i in (39,72,98,0):
        if i in SCALAR+idx:
            u = nf+(SCALAR+idx).index(i)
            fac = min(fac, .4*max(abs(p[i]),1.)/(abs(step[u])+1.e-20))
    dw = step*fac
    bias = -2*fac*np.sum(noise*steps[:,1:].T)/(4*C.shape[1]*(C.shape[1]-1))
    p[SCALAR+idx] += dw[nf:]
    p[81:89] = p[73:81]
    assert p[0]>0 or model["spin"]=="gasP"
    pred = -2*b@dw - dw@G@dw
    info = {k:model[k] for k in ("n","spin","rs","names","basis","ceiling","inverseWidth") if k in model}
    info.update(train=keys,parent=d["fit"],params=p,w=model["w"]+dw[:nf],ridge=ridge,
                rate=rate,limit=limit,stride=stride,idx=SCALAR+idx,delta=dw[nf:],
                effRate=fac,pred=pred,noiseBias=bias,sd=np.std(V@dw),
                affectedNodes=idx,nodeDiag=G.diagonal()[ns:],
                trainCount=len(V),scalarCheck=max(v["err"] for v in results),
                seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss)
    print("fit",tag,"pred/bias/sd/rate",pred,bias,info["sd"],fac,info["seconds"],flush=True)
    out(tag,info)
    return info


if __name__=="__main__":
    train(sys.argv[2],[sys.argv[1]+t for t in ("10","11")])
