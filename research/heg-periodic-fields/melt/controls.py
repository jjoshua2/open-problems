from bonds import features,rootm
import numpy as np,json,itertools
from distinct import basis,start,grok
rng=np.random.default_rng(73030)
def control(n):
    # Affinely deform the least strained triangular supercell in a finite search to square.
    T=np.array([[1.,0.],[.5,np.sqrt(.75)]])
    b=np.arange(-12,13)
    p=np.stack(np.meshgrid(b,b),-1).reshape(-1,2)
    i,j=np.where(p[:,0,None]*p[None,:,1]-p[:,1,None]*p[None,:,0]==n)
    M=np.stack([p[i],p[j]],axis=1)
    M=M[np.argmin(np.linalg.cond(M@T))]
    frac=np.unique(np.rint(p@np.linalg.inv(M)*n).astype(int)%n,axis=0)/n
    assert len(frac)==n
    x=frac*np.sqrt(np.pi*n)+.18*rng.normal(size=(512,n,2))
    d=features(x)[2]
    return dict(M=M.tolist(),strainRatio=np.linalg.cond(M@T),global6=d['sixGlobal'].mean(),distinct=d['sixDistinct'].mean())
def check(g):
    # Direct O(N^3) sum with all three labels different.
    x=rng.random((g.n,g.d))*g.L
    f,D,names=basis(g,x.reshape(1,-1))
    q=np.array([a for a in grok.product(range(-2,3),repeat=3) if a>(0,)*3 and (g.d==3 or not a[2]) and np.dot(a,a)<=4])
    i,j,k=np.array(list(itertools.permutations(range(g.n),3))).T
    vals=[]
    for css in [0,1]:
        A,keys,I,J,L,o,c=(grok._css6_geometry if css else grok._bisp8_geometry)(q,(q*q).sum(1))
        Z=np.exp(2j*np.pi/g.L*x@A[:,:g.d].T)
        spin=np.where(np.arange(g.n)<g.u,1.,-1.)
        t=spin[j]*spin[k] if css else 1.
        w=np.array([(Z[i,a]*Z[j,b]*Z[k,l]*t).sum().real for a,b,l in zip(I,J,L)])
        vals.extend(np.bincount(o,w)/c)
    err=max(abs(f[0,len(D.T):,0]-vals))
    assert err<1e-9
    return err
def spin():
    n=8; x=rng.random((n,2))*np.sqrt(n*np.pi)
    X=np.stack([x[list(ids)+sorted(set(range(n))-set(ids))] for ids in itertools.combinations(range(n),n//2)])
    err=abs(features(X)[2]['spinExcess'].mean())
    assert err<1e-10
    return err
a=dict(spinError=spin(),triangleErrors=[check(start(item)[0]) for item in ['14_30','26_30']],crystals={n:control(n) for n in [26,42,74]})
print(a)
(rootm/'controls.json').write_text(json.dumps(a,indent=1))
