"""O-15: separate backflow gain into nodal vs amplitude parts.
Toy: N=3 spin-polarized electrons, 2D harmonic trap + Coulomb.
D(X)=det[1,x,y]_i * exp(-sum r_i^2/2); Jastrow J; backflow Y=X+t*delta(X).
Corners sign(D(Y))*|D(X)| etc are discontinuous -> kinetic diverges (1D exact demo).
Operational split: dE/dt covariance estimator binned by node distance proxy.
"""
import numpy as np, json
rng=np.random.default_rng(20261223)
N=3; A_BF=-0.15; W=1.0
def detD(X):
    M=np.column_stack([np.ones(N),X[:,0],X[:,1]])
    return np.linalg.det(M)*np.exp(-0.5*np.sum(X*X))
def logJ(X):
    s=0.0
    for i in range(N):
        for j in range(i+1,N):
            r=np.linalg.norm(X[i]-X[j]); s+= -0.35/(1.0+r)
    return s
def delta(X):
    d=np.zeros_like(X)
    for i in range(N):
        for j in range(N):
            if i!=j:
                v=X[i]-X[j]; d[i]+=A_BF*v*np.exp(-np.dot(v,v)/W**2)
    return d
def psi(X,t):
    Y=X+t*delta(X); return detD(Y)*np.exp(logJ(X))
def logabspsi(X,t):
    Y=X+t*delta(X); return np.log(abs(detD(Y)))+logJ(X)
def eloc(X,t,h=2e-3):
    # FD Laplacian of log|psi| + |grad log|psi||^2 ; valid a.e. (away from nodes)
    x=X.ravel().copy(); n=len(x); f0=logabspsi(X,t)
    lap=0.0; grad=np.zeros(n)
    for k in range(n):
        xp=x.copy(); xp[k]+=h; xm=x.copy(); xm[k]-=h
        fp=logabspsi(xp.reshape(N,2),t); fm=logabspsi(xm.reshape(N,2),t)
        lap+=(fp-2*f0+fm)/h**2; grad[k]=(fp-fm)/(2*h)
    kin=-0.5*(lap+np.dot(grad,grad))
    pot=0.5*np.sum(X*X)
    for i in range(N):
        for j in range(i+1,N): pot+=1.0/max(np.linalg.norm(X[i]-X[j]),1e-9)
    return kin+pot
def O_t(X,t,h=1e-4):
    # d log Psi/dt = delta . grad_Y log D(Y)  (a.e.)
    Y=X+t*delta(X); d=delta(X); g=np.zeros_like(X)
    for i in range(N):
        for a in range(2):
            Yp=Y.copy(); Yp[i,a]+=h; Ym=Y.copy(); Ym[i,a]-=h
            g[i,a]=(np.log(abs(detD(Yp)))-np.log(abs(detD(Ym))))/(2*h)
    return np.sum(d*g), np.linalg.norm(g)*abs(detD(Y))  # second: |grad D| proxy
def sample(t,nsteps=60000,step=0.55):
    X=rng.normal(scale=1.1,size=(N,2)); lp=2*logabspsi(X,t); out=[]; acc=0
    for s in range(nsteps):
        Xn=X+rng.normal(scale=step,size=(N,2)); lpn=2*logabspsi(Xn,t)
        if np.log(rng.random())<lpn-lp: X,lp=Xn,lpn; acc+=1
        if s>=10000 and s%5==0: out.append(X.copy())
    return out,acc/nsteps
results={}
for t in [0.0,0.25,0.5,0.75,1.0]:
    cfgs,acc=sample(t)
    E=np.array([eloc(X,t) for X in cfgs])
    # block SE (10 blocks)
    blocks=np.array_split(E,10); bm=np.array([b.mean() for b in blocks])
    se=bm.std(ddof=1)/np.sqrt(10)
    Ot=np.array([O_t(X,t)[0] for X in cfgs])
    dEdt=2*np.mean((E-E.mean())*(Ot-Ot.mean()))
    # node distance proxy: |D(Y)|/|grad D(Y)|
    dist=[]
    for X in cfgs:
        Y=X+t*delta(X); _,gd=O_t(X,t); dist.append(abs(detD(Y))/max(gd,1e-12))
    dist=np.array(dist)
    contrib=(E-E.mean())*(Ot-Ot.mean())
    frac={}
    for q in [0.05,0.1,0.25,0.5]:
        thr=np.quantile(dist,q); frac[str(q)]=float(2*contrib[dist<=thr].sum()/len(E)/dEdt) if dEdt!=0 else None
    results[str(t)]=dict(E=float(E.mean()),se=float(se),acc=float(acc),dEdt=float(dEdt),
                         node_frac=frac,dist_med=float(np.median(dist)))
    print(t,results[str(t)])
# 1D exact divergence demo: psi_eps=tanh(x/eps)*exp(-x^2/2), kinetic integral
print("eps kinetic norm-normalised")
demo={}
for eps in [0.2,0.1,0.05,0.025]:
    x=np.linspace(-4,4,200001); dx=x[1]-x[0]
    p=np.tanh(x/eps)*np.exp(-x*x/2)
    dp=np.gradient(p,dx); kin=0.5*np.sum(dp*dp)*dx; norm=np.sum(p*p)*dx
    demo[str(eps)]=kin/norm; print(eps,kin/norm)
json.dump(dict(toy=results,eps_demo=demo),open('results_neg.json','w'),indent=1)
