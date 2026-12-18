"""Fresh all-electron random walks on the frozen residual distribution."""
from fit import *
tr.cubic.argtypes=[R,P,P,P,I,P,P]
tr.cubic.restype=None
def trace(g,p,s,v,x):
    x=np.ascontiguousarray(x).reshape(-1,42)
    y=np.zeros((len(x),44))
    tr.cubic(2*np.pi/g.L,p.ctypes.data,s.ctypes.data,v.ctypes.data,len(x),x.ctypes.data,y.ctypes.data)
    return y
def setup(r):
    g,c,o,s=init(f'14_{r}')
    v=np.array(models(r)['free']['v'])
    p=Fast(g,c,o,s).c
    fn=Fast(g,np.r_[p,v],7,s)
    return g,c,s,v,p,fn
def direct(r):
    g,c,s,v,p,fn=setup(r)
    seed=530000+100*r
    x,t=fn.walk(seed,count=1536)
    np.save(cache/f'ux{r}',x)
    print(r,'drawn',t,flush=True)
    ref=g.draw(x=x,spec=s)
    q=trace(g,p,s,v,x)
    old=layer(g,c,6,x)
    K=5e5/g.n/g.r**2
    def E(z):return ref[:,5]-K*(z[:,1]+((2*ref[:,6:]+z[:,2:])*z[:,2:]).sum(1))
    e=E(q)
    H=x.shape[:2]
    np.save(cache/f'ue{r}',e.reshape(H))
    log=ref[:,0]+q[:,0]
    err=np.max(abs(fn(x[:,:4])-log.reshape(H)[:,:4].flatten()))
    assert err<1e-7
    kin=ref[:,4]*1e6/g.n/g.r+K*((ref[:,6:]+q[:,2:])**2).sum(1)
    z=q-old
    w=np.exp(-2*z[:,0])
    cost=K*(z[:,2:]**2).sum(1)
    def compare(a,d):
        return pair(np.stack([w,w*a],1).reshape(*H,2),np.stack([np.ones_like(d),d],1).reshape(*H,2))
    a=dict(seed=seed,step=t[0],accept=t[1],err=err,local=descr(e.reshape(H)),log_rhat=rh(log.reshape(H)),
           kinetic_gap=se((e-kin).reshape(H)),identity_gap=se((e-E(old)-cost).reshape(H)),
           gain=compare(e+cost,e),crosscheck=compare(E(old),E(old)+cost),
           ess=w.mean()**2/(w*w).mean(),max_share=w.reshape(H).sum(1).max()/w.sum())
    print(r,a,flush=True)
    a['compression']=compression(fn,x[:,np.linspace(0,H[1]-1,32).astype(int)],seed)
    record(f'direct{r}',a)
if __name__=='__main__':
    for r in sys.argv[1:]:direct(int(r))
