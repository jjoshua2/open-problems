"""Symmetric one tensor, hole-transformed on the odd sublattice. Proposal only."""
import numpy as np, scipy.optimize as opt, math, sys,json
q=np.array([int(s) for s in sys.argv[1].split(',')]); d=len(q)
m=int(sys.argv[2]); g=1.5
tr=[np.where(np.triu(q[:,None]+q==n)) for n in range(2)]
npar=sum(len(r) for r,c in tr)
def make(x):
    a=np.zeros((2,m,d,d));k=0
    for n,(r,c) in enumerate(tr):
        v=x.reshape(npar,m)[k:k+len(r)]
        a[n,:,r,c]=v;a[n,:,c,r]=v;k+=len(r)
    return a
def mix(a,b):
    return (a.reshape(-1,d*d).T@b.reshape(-1,d*d)).reshape(d,d,d,d).transpose(0,2,1,3).reshape(d*d,d*d)
def energy(x):
    a=make(x)
    E=mix(a,a)
    ev,u=np.linalg.eigh(E)
    v=u[:,-1].reshape(d,d);z=ev[-1]
    b=np.arange(m)[None,:,None,None]*a
    b[:,:-1]+=np.array([-g,g])[:,None,None,None]*np.sqrt(np.arange(1,m))[None,:,None,None]*a[:,1:]
    w=(a@v)
    loc=(w*(v@b)).sum()/z
    h=(w[0]@a[1]).sum(0)
    kin=-2*(h*h).sum()/z**2
    return loc+kin-g*g/4
rng=np.random.default_rng(155)
x=rng.normal(0,.12,(npar,m))/(np.arange(m)+1)
for i in range(npar):x[i,0]+=0.45
for k in [75,250,700]:
    r=opt.minimize(energy,x.reshape(-1),method='L-BFGS-B',options=dict(maxiter=k,maxcor=25,ftol=1e-13,gtol=1e-8))
    print(q,m,r.fun,r.nit,r.message,flush=True);x=r.x
    a=make(x)/abs(x).max()
    fact=np.array([math.factorial(j) for j in range(m)])
    y=np.rint(a/(fact[None,:,None,None]**.5)*10**8).astype(np.int64)
    with open("trial"+str(d)+".json",'w') as f:json.dump({"q":q.tolist(),"a":y.tolist()},f)
