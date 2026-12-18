from rule import *
import square74
def test(item):
    g,c,o,s=init(item);assert g.n==74 and o==2
    L=library("big");v=np.zeros(23);v[18]=law(g)
    native=ct.CDLL('./modes/long.so')
    native.walk.argtypes=[R,P,I,P,P,I,I,I,I,I,P,P];native.walk.restype=None
    key='law-'+item
    p=Fast(g,c,o,s)
    seed=2174000+g.r
    x=np.empty((24,512,148));t=np.zeros(2)
    native.walk(*p.args,seed,24,1500,10,512,x.ctypes.data,t.ctypes.data)
    print(key,'drawn',t,flush=True)
    h=x.shape[:2]
    y=x.reshape(-1,148)
    a=np.zeros((len(y),154))
    amplib.sample(2,74,37,g.r,p.p.ctypes.data,0,len(y),0,0,0,0.,y.ctypes.data,a.ctypes.data,None,None)
    z=layer(g,c,o,x)
    d=dets(g,x,[v*0,v],L)
    G=a[:,None,6:]+d[:,:,3:]+z[:,None,2:]
    K=5e5/g.r**2/g.n;V=a[:,4]*1e6/g.n/g.r
    E=V[:,None]-K*(a[:,2,None]+z[:,1,None]+d[:,:,2]+(G*G).sum(2))
    e=E[:,1];b=E[:,0];kin=V+K*(G[:,1]**2).sum(1)
    l=a[:,0]+z[:,0]+d[:,1,0]
    w=np.exp(2*(d[:,0,0]-d[:,1,0]))
    gain=pair(np.stack([w,w*b],1).reshape(*h,2),np.stack([np.ones_like(e),e],1).reshape(*h,2))
    pars=dict(base=p.p,coeff=c)
    portable=square74.make(g.n,g.r)
    ref=[portable(pars,t*g.r)[1] for t in x[:,0]]
    err=max(abs(l.reshape(h)[:,0]-ref))
    assert err<1e-7,err
    a0=g.draw(x=x[:,0])
    baseline=a0[:,5]-K*(z[::512,1]+((2*a0[:,6:]+z[::512,2:])*z[::512,2:]).sum(1))
    np.testing.assert_allclose(b[::512],baseline,atol=1e-5,rtol=0)
    ans=dict(seed=seed,shape=h,err=err,step=t[0],accept=t[1],local=descr(e.reshape(h)),kinetic_gap=se((e-kin).reshape(h)),log_rhat=rh(l.reshape(h)),gain=gain,ess=w.mean()**2/(w*w).mean(),maxw=w.max(),share=w.reshape(h).sum(1).max()/w.sum(),flips=int((d[:,0,1]!=d[:,1,1]).sum()))
    print(key,ans,flush=True)
    save(key,ans)
    np.savez(root/(key+'.npz'),**pars)
if __name__=='__main__':
    for i in sys.argv[1:]:test(i)
