from verify import *
def repeat(item):
    key='all-'+item
    g,v,c=source(item)
    node=np.load(root/(key+'.npz'))['node']
    fn=New(g,node,c)
    fn.sim=library('fastmode').simulate
    seed=2480000+1000*g.n+g.r
    x,t=fn.sample(seed,chains=40,count=2048)
    print(item,'drawn',t,flush=True)
    h=x.shape[:2]
    np.save(cache/('fresh'+item),x)
    e,kin,sign,l,G,_=details(g,x,c,node)
    err=max(abs(fn(x[:,0])-l.reshape(h)[:,0]))
    assert err<1.e-7
    a=amplitude(g,x,c)
    z=det(g,x,v)[:,0]
    w=np.exp(2*(a[:,0]+z[:,0]-l))
    K=5e5/g.n/g.r**2
    b=a[:,4]*1e6/g.n/g.r-K*(a[:,2]+z[:,2]+((a[:,6:]+z[:,3:])**2).sum(1))
    gain=pair(np.stack([w,w*b],1).reshape(*h,2),np.stack([np.ones_like(e),e],1).reshape(*h,2))
    ans=dict(seed=seed,shape=h,err=err,step=t[0],accept=t[1],local=descr(e.reshape(h)),kinetic_gap=se((e-kin).reshape(h)),log_rhat=rh(l.reshape(h)),gain=gain,ess=w.mean()**2/(w*w).mean(),maxw=w.max()/w.mean())
    np.savez(cache/('freshobs'+item),l=l,e=e)
    print(item,ans,flush=True)
    ans['compression']=compression(fn,x[:,::64],seed)
    save('repeat'+item,ans)
if __name__=='__main__':
    for item in sys.argv[1:]:repeat(item)
