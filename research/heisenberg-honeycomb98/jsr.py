import numpy as np, time, sys, os, jastrow as J
g=np.load('geom.npz'); nn=g['nn'].astype(np.int32); N=98
bi=nn[:,0].copy(); bj=nn[:,1].copy()
hop=np.zeros((N,N))
for i,j in nn: hop[i,j]=hop[j,i]=-1
e,vv=np.linalg.eigh(hop)
f=np.ascontiguousarray(vv[:,:49]@vv[:,:49].T)
if len(sys.argv)>5:
    f=np.ascontiguousarray(np.load(sys.argv[5])['f'])
cls=J.classes().astype(np.int64)
K=int(cls.max()+1)
# features
IU=np.triu_indices(N,1)
feat_cls=cls[IU]
def feats(x):
    prod=x[IU[0]]*x[IU[1]]
    out=np.zeros(K)
    np.add.at(out, feat_cls, prod)
    return out

seed=int(sys.argv[1]); steps=int(sys.argv[2]); rate=float(sys.argv[3]); out=sys.argv[4]
rng=np.random.default_rng(seed); np.random.seed(seed)
chains=24
X=np.array([rng.permutation(np.repeat([1.,-1.],49)) for _ in range(chains)])
vj=np.zeros(K)
if len(sys.argv)>6: vj=np.load(sys.argv[6])['vj'].copy()
hist=[]; t0=time.time()
for it in range(steps):
    for c in range(chains):
        for s in range(60 if it==0 else 3):
            X[c],acc=J.sweep(f,X[c],cls,vj,bi,bj,None,0)
    E=np.array([J.local_energy(f,X[c],cls,vj,bi,bj) for c in range(chains)])
    O=np.array([feats(X[c]) for c in range(chains)])
    Oc=O-O.mean(0); ec=E-E.mean()
    grad=Oc.T@ec/len(E)
    A=Oc.T@Oc/len(E)
    d=np.sqrt(np.diag(A))+1e-8
    A=A/d/d[:,None]
    A[np.diag_indices(K)] += 1e-2
    dv=-rate*np.linalg.solve(A, grad/d)/d
    dv=np.clip(dv,-0.05,0.05)
    vj=vj+dv
    hist.append(E.mean()/N)
    if it%5==4 or it==0:
        print(f'step {it+1}: E/N {np.mean(hist[-5:]):.6f} se {E.std(ddof=1)/np.sqrt(len(E))/N:.2e} |dv| {np.abs(dv).max():.4f} {time.time()-t0:.0f}s', flush=True)
    np.savez(out, vj=vj, f=f, hist=np.array(hist), X=X)
print('done', out, flush=True)
