from iterate import *
import targets,square74
def big(item):
    n,r=map(int,item.split('_'))
    P=params_for(n,r,'joint');base=P['base'];c=P['coeff']
    g=SimpleNamespace(n=n,u=n//2,d=2,r=r,L=np.sqrt(n*np.pi),p=base)
    assert len(base)==41
    lib=ct.CDLL('./cycles/size.so')
    lib.sample.argtypes=targets.native.sample.argtypes;lib.sample.restype=None
    seed=3900000+n*100+r
    step=.21*(30/r)**.25*(14/n)**.15
    h=(16,448)
    a=np.empty((*h,7+2*n))
    p=np.r_[packed(g,c,2),.01]
    def call(m,x,y):lib.sample(2,n,n//2,r,base.ctypes.data,seed,m,1200,h[1],4,step,x,y.ctypes.data,p.ctypes.data,None)
    call(h[0],None,a)
    print(item,'sampled',a[:,-1,6].mean(),flush=True)
    x=a[:,:,7:].copy().reshape(-1,2*n);z=layer(g,c,2,x)
    np.save(cache/('big'+item),a)
    f=square74.make(n,r)
    err=max(abs(np.array([f(P,r*t)[1] for t in x[::h[1]]])-a[:,0,0]))
    assert err<1e-6,err
    K=5e5/n/r**2
    results={}
    for s in [.01,0.,.01*74/n if n!=74 else .005,.015]:
        p[-1]=s
        y=np.empty((len(x),6+2*n));call(len(x),x.ctypes.data,y)
        E=y[:,5]-K*(z[:,1]+2*(y[:,6:]*z[:,2:]).sum(1))
        w=np.exp(2*(y[:,0]-a[:,:,0].ravel()))
        tab=np.stack([w,w*E],1).reshape(*h,2)
        if s==.01:
            ref=tab
            kin=1e6*y[:,4]/n/r+K*(y[:,6:]**2).sum(1)
            results.update(local=descr(E.reshape(h)),gap=se((E-kin).reshape(h)),logrh=rh(a[:,:,0]),err=err,seed=seed)
        else:results[str(s)]=dict(cost=pair(tab,ref),ess=w.mean()**2/(w*w).mean())
        print(item,s,str(results)[-210:],flush=True)
        (out/'data'/('large'+item+'.json')).write_text(json.dumps(results,indent=1))
if __name__=='__main__':
    for i in sys.argv[1:]:big(i)
