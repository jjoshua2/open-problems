from rule import *
import square74
def run(item,repeat=False):
    g,c,o,s=init(item)
    assert g.n==74 and o==2 and len(g.p)==41
    import targets
    lib=ct.CDLL('./modes/mala.so')
    lib.sample.argtypes=targets.native.sample.argtypes;lib.sample.restype=None
    seed=(2714000 if repeat else 2294000)+g.r
    p=packed(g,c,2)
    h=(28,768) if repeat else (24,768)
    a=np.empty((*h,155))
    step=.21*(30/g.r)**.25*(14/g.n)**.15
    lib.sample(2,74,37,g.r,g.p.ctypes.data,seed,h[0],1400,h[1],4,step,None,a.ctypes.data,p.ctypes.data,None)
    np.save(cache/("gradwalk"+item+str(repeat)),a)
    print(item,'accept',a[:,-1,6].mean(),flush=True)
    x=a[:,:,7:].copy().reshape(-1,148)
    z=layer(g,c,o,x)
    K=5e5/g.r**2/g.n
    ref=g.draw(x=x)
    b=ref[:,5]-K*(z[:,1]+((2*ref[:,6:]+z[:,2:])*z[:,2:]).sum(1))
    w=np.exp(2*(ref[:,0]+z[:,0]-a[:,:,0].ravel()))
    n=a.reshape(-1,155)
    obs=np.empty((len(x),154))
    lib.sample(2,74,37,g.r,g.p.ctypes.data,0,len(x),0,0,0,0.,x.ctypes.data,obs.ctypes.data,p.ctypes.data,None)
    np.testing.assert_allclose(obs[:,:6],n[:,:6],atol=1e-6,rtol=0)
    e=n[:,5]-K*(z[:,1]+2*(obs[:,6:]*z[:,2:]).sum(1))
    gain=pair(np.stack([w,w*b],1).reshape(*h,2),np.stack([np.ones_like(e),e],1).reshape(*h,2))
    y=x[::h[1]].copy()
    phi=square74.make(74,g.r)
    pars=dict(base=g.p,coeff=c)
    err=max(abs(np.array([phi(pars,g.r*t)[1] for t in y])-a[:,0,0]))
    r=np.zeros((len(y),154))
    amplib.sample(2,74,37,g.r,g.p.ctypes.data,0,len(y),0,0,0,0.,y.ctypes.data,r.ctypes.data,None,None)
    u=np.zeros(23);u[18]=law(g)
    d=dets(g,y,[u],library('big'))[:,0]
    G=r[:,6:]+d[:,3:]+z[::h[1],2:]
    energy=r[:,4]*1e6/g.n/g.r-K*(r[:,2]+d[:,2]+z[::h[1],1]+(G*G).sum(1))
    np.testing.assert_allclose(e[::h[1]],energy,atol=1e-5,rtol=0)
    assert err<1e-7
    kin=n[:,4]*1e6/g.n/g.r+K*(obs[:,6:]**2).sum(1)
    ans=dict(seed=seed,step=step,shape=h,err=err,accept=a[:,-1,6].mean(),local=descr(e.reshape(h)),kinetic_gap=se((e-kin).reshape(h)),log_rhat=rh(a[:,:,0]),gain=gain,ess=w.mean()**2/(w*w).mean(),maxw=w.max(),share=w.reshape(h).sum(1).max()/w.sum())
    print(item,ans,flush=True)
    save(("replicate" if repeat else "langevin")+item,ans)
if __name__=='__main__':
    for i in sys.argv[1:]:run(i.strip("+"),i.endswith("+"))
