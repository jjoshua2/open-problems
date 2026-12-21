import sys,time
sys.path.insert(0,'modes')
from verify import *
from relax import raw
from types import SimpleNamespace
out=Path('cycles')
fast=library('fastmode')
def start(item):
    n,r=map(int,item.split('_'));d=3 if n==14 else 2
    f=Path('modes')/(('cycle-' if item=='14_30' else 'all-')+item+'.npz')
    if not f.exists():f=Path('nodes')/('params-'+item+'.npz')
    p=dict(np.load(f))
    g=SimpleNamespace(n=n,u=n//2,d=d,r=r,L=(n*(4*np.pi/3 if d==3 else np.pi))**(1/d),p=p['base'])
    return g,np.pad(p['node'],(0,23-len(p['node']))),p['field']
def drawnew(g,v,c,seed,m,k):
    fn=New(g,v,c);fn.sim=fast.simulate
    x,t=fn.sample(seed,chains=m,count=k)
    return x,t,fn
def initial(item):
    g,v,c=start(item)
    x,t,fn=drawnew(g,v,c,3200000+1000*g.n+g.r,24,640)
    a=details(g,x,c,v)
    np.savez(cache/('init'+item),x=x,e=a[0],l=a[3],G=a[4])
    print(item,t,se(a[0].reshape(x.shape[:2])),flush=True)
def matrix(g,x,e,G,v,c):
    n=len(e);K=5e5/g.n/g.r**2
    h=1.e-5
    r,t=evals(g,x,e,G,v,v+np.eye(23)*h,dress)
    O=(r-1)/h;O-=O.mean(0);T=r*(t-e[:,None])/h
    e=e-e.mean()
    N=O.T@(T+e[:,None]*O)/n;N=(N+N.T)/2
    cap=6 if g.d==3 else 1.5
    mu=np.vstack([raw(g,q)[:,:,0].copy() for q in chunks(x,384)]).mean(0)
    H=np.zeros((len(mu),len(mu)));F=[]
    for q in chunks(x,384):
        z=raw(g,q)
        a=z.transpose(0,2,1)@c[:-1]
        b=(a[:,0]+c[-1])/cap
        p=(1+b**6)**(-7/6);dp=-7*p*b**5/(cap*(1+b**6))
        f=z[:,:,0]-mu
        U=z[:,:,1:]*p[:,None,None]+(dp[:,None]*f)[:,:,None]*a[:,None,1:]
        W=U.transpose(0,2,1).reshape(-1,len(mu))
        H+=K*(W.T@W)/n
        F.append(p[:,None]*f)
    F=np.vstack(F);F-=F.mean(0)
    C=(T+2*e[:,None]*O).T@F/n
    B=2*(F.T*e)@F/n
    L=np.linalg.inv(np.linalg.cholesky(H+.0005*np.diag(H.diagonal())))
    d,R=np.linalg.eigh(L@B@L.T)
    Q=(L.T@R/(1+d.clip(0)))@R.T@L
    D=np.sqrt(N.diagonal().clip(.001))
    A=N/D/D[:,None]
    reg=max(.01,.01-np.linalg.eigvalsh(A).min())
    P=np.linalg.inv(A+np.eye(len(D))*reg)/D/D[:,None]
    f=O.T@e/n;b=F.T@e/n
    w,U=np.linalg.eigh(P)
    S=U*np.sqrt(w.clip(0))
    strength=np.linalg.eigvalsh(S.T@C@Q@C.T@S).max()
    C*=min(1,np.sqrt(.85/max(strength,1e-9)))
    steps={}
    u=np.zeros_like(v);a=np.zeros_like(b)
    for j in range(1,9):
        u=-P@(f+C@a)
        a=-Q@(b+C.T@u)
        if j in [1,2,4,8]:
            steps[str(j)]=(u,np.r_[a,-mu@a])
    steps['amp']=(v*0,np.r_[-Q@b,mu@Q@b])
    steps['node']=steps['1'][0],0*c
    return steps,strength
def trainone(item):
    g,v,c=start(item)
    z=np.load(cache/('init'+item+'.npz'));x=z['x']
    n=12*640
    steps,strength=matrix(g,x[:12],z['e'][:n],z['G'][:n],v,c)
    p={k:np.r_[u,a] for k,(u,a) in steps.items()}
    np.savez(cache/('steps'+item),**p)
    print(item,'strength',strength,flush=True)
    K=5e5/g.n/g.r**2
    X=x[12:]
    r,t=evals(g,X,z['e'][n:],z['G'][n:],v,[v+u for u,a in steps.values()],dress)
    def amp(c):return calc(g,X,c) if g.d==3 else layer(g,c,6,X)
    base=amp(c)
    for i,(u,a) in enumerate(steps.values()):
        d=amp(c+a)-base
        r[:,i]*=np.exp(d[:,0]);t[:,i]+=K*(d[:,2:]**2).sum(1)
    result=report(X,z['e'][n:],r,t,steps)
    for k in result:result[k]['step']=p[k].tolist()
    print(item,[(k,np.round([*a['gain'],a['ess']],3).tolist()) for k,a in result.items()],flush=True)
    (out/'data'/('screen'+item+'.json')).write_text(json.dumps(dict(strength=strength,result=result),indent=1))
if __name__=='__main__':
    for i in sys.argv[1:]:trainone(i)
