from verify import *
def run(item):
    g,v,c=source(item)
    assert g.d==3
    model=json.load(open(root/'data'/('curvature'+item+'.json')))['weight']
    a=np.array(model['v'])
    node=np.load(root/('all-'+item+'.npz'))['node']
    fn=New(g,node,a)
    seed=2360000+1000*g.n+g.r
    x,t=fn.sample(seed,chains=32,count=1280)
    h=x.shape[:2]
    print(item,'drawn',t,flush=True)
    e,kin,sign,l,G,_=details(g,x,a,node)
    err=max(abs(fn(x[:,0])-l.reshape(h)[:,0]))
    assert err<1.e-7
    ans=dict(seed=seed,shape=h,err=err,step=t[0],accept=t[1],v=node.tolist(),local=descr(e.reshape(h)),kinetic_gap=se((e-kin).reshape(h)),log_rhat=rh(l.reshape(h)))
    K=5e5/g.n/g.r**2
    z=amplitude(g,x,a)
    d=calc(g,x,c)-calc(g,x,a)
    for k,b in [('increment',None),('parent',v),('unified',zero)]:
        if b is None:
            log=d[:,0]
            val=e
        else:
            q=det(g,x,b)[:,0]
            log=d[:,0]+q[:,0]+z[:,0]-l
            val=z[:,4]*1e6/g.n/g.r-K*(z[:,2]+q[:,2]+((z[:,6:]+q[:,3:])**2).sum(1))
        w=np.exp(2*log)
        val=val+K*(d[:,2:]**2).sum(1)
        gain=pair(np.stack([w,w*val],1).reshape(*h,2),np.stack([np.ones_like(e),e],1).reshape(*h,2))
        ans[k]=dict(gain=gain,ess=w.mean()**2/(w*w).mean(),maxw=w.max()/w.mean())
    print(item,ans['local'],ans['log_rhat'],ans['increment'],ans['parent'],ans['unified'],flush=True)
    ans['compression']=compression(fn,x[:,::48],seed)
    save('cycle-'+item,ans)
    np.savez(root/('cycle-'+item+'.npz'),base=g.p,node=node,field=a)
    np.save(cache/('newmodecycle-'+item),x)
if __name__=='__main__':
    for i in sys.argv[1:]:run(i)
