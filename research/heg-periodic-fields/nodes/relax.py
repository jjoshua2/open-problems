"""Refit log amplitude on the new nodes with a pullback of the limiter derivative."""
from stable import *
from shells import sl
def raw(g,x):
    x=np.ascontiguousarray(x).reshape(-1,g.n*g.d)
    f=modes(g,x,6)
    z=np.zeros((len(x),24 if g.d==3 else 8,1+g.n*g.d))
    if g.d==3:powers(len(x),2*np.pi/g.L,x.ctypes.data,z.ctypes.data)
    else:sl.shells(g.n,g.L,len(x),x.ctypes.data,z.ctypes.data)
    return np.concatenate([f,z],1)
def relax(item):
    g=Gas(*map(int,item.split('_')))
    x=np.load(cache/f'nwalk{item}.npy')
    e=np.load(cache/f'stable{item}.npy')[:,0].reshape(x.shape[:2])
    v=getj(g);cap=6 if g.d==3 else 1.5;K=5e5/g.n/g.r**2
    m=24
    mu=np.vstack([raw(g,q)[:,:,0].copy() for q in chunks(x[:2],512)]).mean(0)
    A=np.zeros((len(mu),len(mu)));l=np.zeros(len(mu))
    E=e[:m].ravel()-e[:m].mean()
    for i,q in enumerate(chunks(x[:m],512)):
        z=raw(g,q)
        t=z.transpose(0,2,1)@v[:-1]
        a=(t[:,0]+v[-1])/cap
        p=(1+a**6)**(-7/6)
        dp=-7*p*a**5/(cap*(1+a**6))
        f=z[:,:,0]-mu
        U=z[:,:,1:]*p[:,None,None]+(dp[:,None]*f)[:,:,None]*t[:,None,1:]
        W=U.transpose(0,2,1).reshape(-1,len(mu))
        A+=K*(W.T@W)
        l+=f.T@(p*E[i*512:i*512+len(q)])
    c=-np.linalg.solve(A+.0001*np.diag(A.diagonal()),l)
    new=v+np.r_[c,-mu@c]
    y=[]
    for q in chunks(x[m:],512):
        z=raw(g,q)
        d=contract(z,new,cap)-contract(z,v,cap)
        y.append(np.stack([np.exp(2*d[:,0]),K*(d[:,1:]**2).sum(1)],1))
    d=np.vstack(y).reshape(*e[m:].shape,2)
    w=d[:,:,0]
    d[:,:,1]=w*(e[m:]+d[:,:,1])
    ans=dict(v=new.tolist(),pred=-l@c/len(E),ess=w.mean()**2/(w*w).mean(),gain=pair(np.stack([np.ones_like(w),e[m:]],2),d))
    print(item,ans['pred'],ans['gain'],ans['ess'],flush=True)
    store('relax'+item,ans)
if __name__=='__main__':
    for q in sys.argv[1:]:relax(q)
