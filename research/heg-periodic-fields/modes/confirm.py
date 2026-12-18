from verify import *
from rule import law
def jaxdraw(g,c,v,seed):
    import jax
    jax.config.update("jax_enable_x64",True)
    import jax.numpy as jnp
    p=dict(base=g.p,node=v[:19],field=c)
    f=tested.build(instance(g))
    rng=np.random.default_rng(seed)
    chains=32
    x=rng.uniform(-.5*g.L,.5*g.L,(chains,g.d*g.n))
    def log(x):return f(p,x*g.r)[1]
    @jax.jit
    def run(state,noise,unif,step):
        def transition(s,r):
            x,l=s
            y=x+r[0]*step
            y=y-jnp.round(y/g.L)*g.L
            z=log(y)
            accept=r[1]<2*(z-l)
            return (jnp.where(accept[:,None],y,x),jnp.where(accept,z,l)),accept
        return jax.lax.scan(transition,state,(noise,unif))
    s=x,jax.jit(log)(x)
    h=.16
    kept=[]
    for i in range(-40,192):
        size=50 if i<0 else 56
        s,a=run(s,rng.normal(size=(size,*x.shape)),np.log(rng.random((size,chains))),h)
        if i<0:h*=np.exp(float(np.asarray(a).mean())-.5)
        else:kept.append((np.asarray(s[0]),np.asarray(a).mean()))
    print('JAX',h,np.mean([b for _,b in kept]),flush=True)
    return np.stack([a for a,_ in kept],1),[h,np.mean([b for _,b in kept])]
def run(key):
    kind,item=key.split('-')
    g,v,c=source(item)
    start=np.r_[v,np.zeros(6)]
    models={'parent':start}
    new=start.copy()
    if kind=='spin':new[17]=.014
    elif kind=='law':new[18]=law(g)
    else:
        m=json.load(open(root/'data'/('joint'+item+'.json')))['models']
        new=np.array(m[kind]['v'])
        models['refit']=np.array(m['old']['v'])
        models['withBoth']=np.array(m['oldBoth']['v'])
    fn=New(g,new,c)
    seed={'all':1750000,'spin':1810000,'law':1880000}[kind]+1000*g.n+g.r
    if kind=='spin':x,t=jaxdraw(g,c,new,seed)
    else:x,t=fn.sample(seed,chains=36,count=1024)
    print(key,'drawn',t,flush=True)
    h=x.shape[:2]
    e,kin,sg,l,G,_=details(g,x,c,new)
    err=max(abs(fn(x[:,0])-l.reshape(h)[:,0]))
    assert err<1e-7
    ans=dict(seed=seed,shape=h,err=err,step=t[0],accept=t[1],v=new.tolist(),local=descr(e.reshape(h)),kinetic_gap=se((e-kin).reshape(h)),log_rhat=rh(l.reshape(h)))
    # Analyze comparison determinants directly with the same positive amplitude.
    z=dets(g,x,[new,*models.values()],fund if kind!='all' else dress)
    a=amplitude(g,x,c)
    for i,k in enumerate(models,1):
        b=a[:,4]*1e6/g.n/g.r-5e5/g.n/g.r**2*(a[:,2]+z[:,i,2]+((a[:,6:]+z[:,i,3:])**2).sum(1))
        w=np.exp(2*(z[:,i,0]-z[:,0,0]))
        gain=pair(np.stack([w,w*b],1).reshape(*h,2),np.stack([np.ones_like(e),e],1).reshape(*h,2))
        ans[k]=dict(gain=gain,ess=w.mean()**2/(w*w).mean(),maxw=w.max(),share=w.reshape(h).sum(1).max()/w.sum(),flips=int((z[:,i,1]!=sg).sum()))
    print(key,ans['local'],ans['log_rhat'],[(k,ans[k]['gain']) for k in models],flush=True)
    ans['compression']=compression(fn,x[:,::48],seed)
    save(key,ans)
    if kind!='spin':
        np.savez(root/(key+'.npz'),base=g.p,node=new if kind=='all' else new[:19],field=c)
        np.save(cache/('newmode'+key),x)
if __name__=='__main__':
    for q in sys.argv[1:]:run(q)
