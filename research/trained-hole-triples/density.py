"""Density implementation. Same pilot/score split and spin-resolved scattering paths."""
from core import *
from collections import defaultdict
import importlib.util

def negative(q):return canon(-i for i in q)
def q2(q):return sum((min(i,8-i) if hub else i)**2 for i in q)
@lru_cache(None)
def star(q):
    return tuple(sorted({canon(s*k for s,k in zip(signs,t)) for t in itertools.permutations(q) for signs in axes}))
@lru_cache(None)
def estimate(q):
    vals=[]
    for k in star(q):
        r=np.exp(1j*dk*(X[fit]@np.array(k)))
        m=sum(plus(a,k) not in occset for a in occ)
        vals.append((r[:,:n].sum(1)*r[:,n:].sum(1).conj()).real.mean()/(2*m*m))
    return np.mean(vals)
t2=np.array([estimate(minus(z[0][0][1],z[0][0][0])) for z in pairs])
prod,connected,_,lead=coefficients(t2)
# Project the connected triples onto a basis of distinct-particle density
# products. For each assignment C(G,H) enters with the direct sign, while
# C(G',H') from exchanging the final same-spin particles enters negatively.
lookup={};entries=[]
for i,z in enumerate(T):
    if len(z[0]) not in (1,2):continue
    (b,Bp),(c,Cp)=z[1] if len(z[0])==1 else z[0]
    for sign,t,w in [(1,Bp,Cp),(-1,Cp,Bp)]:
        G,H=sorted([minus(b,t),minus(c,w)])
        if not hub and max(q2(G),q2(H))>3:continue
        j=lookup.setdefault((G,H),len(lookup))
        entries.append((i,j,sign))
assert len(lookup)
M=np.zeros((len(T),len(lookup)))
for i,j,sign in entries:M[i,j]+=sign
a,_,rank,_=np.linalg.lstsq(M,connected,rcond=1e-10)
assert np.isfinite(a).all()
frac=1-np.sum((M@a-connected)**2)/np.sum(connected**2)
note("projection",M.shape,rank,frac)
# For G=H there are two identical assignments in the density product.
freq={};terms=[]
for (G,H),j in lookup.items():
    if abs(a[j])<1e-16:continue
    assert abs(a[lookup[tuple(sorted([negative(G),negative(H)]))]]-a[j])<1e-9
    r=plus(G,H)
    ids=[freq.setdefault(k,len(freq)) for k in (r,negative(G),negative(H),negative(r))]
    terms.append((*ids,a[j]/(1+(G==H))))
assert terms
R,G,H,W=np.array(terms)[:,:4].T.astype(int)
co=np.array(terms)[:,-1]
ks=np.array(list(freq))*dk
def value(rho,dr=False):
    out=0.
    if dr: grad=np.zeros_like(rho)
    for t in range(2):
        u=rho[:,t];v=rho[:,1-t]
        y=co*(v[:,G]*v[:,H]-v[:,W])
        out=out+np.sum(u[:,R]*y,1)
        if dr:
            for i,j in enumerate(R):
                grad[:,t,j]+=y[:,i]
                g=co[i]*u[:,j]
                grad[:,1-t,G[i]]+=g*v[:,H[i]]
                grad[:,1-t,H[i]]+=g*v[:,G[i]]
                grad[:,1-t,W[i]]-=g
    assert np.max(abs(out.imag))<1e-8
    if dr:return out.real,grad
    return out.real
def gas(x):
    ph=np.exp(1j*(x.reshape(-1,2,n,dim)@ks.T))
    q,g=value(ph.sum(2),True)
    return q,((1j*ph*g[:,:,None,:])@ks).real
if not hub:
    q=[];pen=[]
    for k in range(0,len(X),256):
        x=X[k:k+256];a0,g=gas(x)
        q.append(a0)
        pen.append(np.sum(g*g,axis=(1,2,3))/(2*sites))
    Q=np.concatenate(q);pen=np.concatenate(pen)
    v=np.random.default_rng(301).normal(size=X[:8].shape)
    q,g=gas(X[:8]);h=1e-6
    fd=(gas(X[:8]+h*v)[0]-gas(X[:8]-h*v)[0])/(2*h)
    err=float(np.max(abs(fd-(g.reshape(v.shape)*v).sum((1,2)))))
    assert err<1e-7
else:
    root=Path(os.environ["SOURCE"])
    params=root/parent["params"]
    assert hashlib.sha256(params.read_bytes()).hexdigest()==parent["sha"]
    spec=importlib.util.spec_from_file_location("host",root/parent["state"])
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    host=module.build(str(params))
    configs=data["X"]
    waves=np.exp(1j*(pts@ks.T))
    rho=configs.reshape(-1,2,64)@waves
    Q=value(rho)
    nn=np.array([[8*((i//8+a)%8)+(i%8+b)%8 for a,b in [(1,0),(0,1),(-1,0),(0,-1)]] for i in range(64)])
    src=np.arange(128).repeat(4)
    dst=np.r_[nn.ravel(),nn.ravel()+64]
    pen=np.zeros(len(X));err=0.
    ids=np.where(test)[0]
    for off in range(0,len(ids),32):
        ix=ids[off:off+32]
        b=configs[ix]
        w,k=np.nonzero((b[:,src]==1)&(b[:,dst]==0))
        i=src[k];j=dst[k];r=np.arange(len(w))
        y=b[w].copy();y[r,i]=0;y[r,j]=1
        prefix=b.cumsum(1)
        sgn=1-2*((prefix[w,np.maximum(i,j)-1]-prefix[w,np.minimum(i,j)])%2)
        hop=sgn*S[ix[w]]*np.exp(host(y)-A[ix[w]]).real
        base=(8*(b[:,:64]*b[:,64:]).sum(1)-np.bincount(w,weights=hop))/sites
        err=max(err,float(abs(base-E[ix]).max()))
        rr=rho[ix[w]].copy()
        rr[r,i//64]+=waves[j%64]-waves[i%64]
        dq=value(rr)-Q[ix[w]]
        pen[ix]=np.bincount(w,weights=hop*dq**2)/(2*sites)
        if off==0:assert np.max(abs(dq+Q[ix[w]]-value(y.reshape(-1,2,64)@waves)))<1e-9
    assert err<1e-6
note("derivative or hop replay error",err)
q=Q[test]-Q[fit].mean();e=E[test];p=pen[test];nt=B-B//3
def chain(v):return v.reshape(-1,nt).mean(0)
def leave(v):return (nt*v.mean()-chain(v))/(nt-1)
def stderr(v):return float(np.std(v)*np.sqrt(nt-1))
def testarm(sign):
    # Real signed multiplier. Use the Dirichlet identity to keep
    # the difference paired, with no derivative of an estimator.
    w=(1+sign*q)**2
    d=e.mean()-((w*e).mean()+p.mean())/w.mean()
    j=leave(e)-(leave(w*e)+leave(p))/leave(w)
    inf=np.abs((e-e.mean())*(w-w.mean())+p)
    return dict(gain=float(d),se=stderr(j),energy=float(e.mean()-d),peak_share=float(inf.max()/inf.sum()),
                norm=float(w.mean()),min_multiplier=float((1+sign*q).min()),max_multiplier=float((1+sign*q).max()))
result=dict(pr=job,sha256=digest,parent=float(e.mean()),chain_se=stderr(leave(e)),
    nfit=int(fit.sum()),ntest=int(test.sum()),terms=len(co),rank=int(rank),projected_fraction=float(frac),
    penalty=float(p.mean()),qsd=float(q.std()),replay_error=err,
    arms={"unit":testarm(1),"reverse":testarm(-1)})
print("RESULT",json.dumps(result,allow_nan=False))
Path("result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
np.savez_compressed("direction.npz",ks=ks,terms=np.array(terms),center=Q[fit].mean(),t2=t2)
