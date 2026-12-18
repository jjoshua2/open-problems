"""Small population diagnostic only. No claim of a converged fixed-node bound."""
from verify import *
def project(tau,plain=False,size=128,reps=8,offset=0):
    item='14_90'
    g,v,c=source(item)
    if plain:v=np.r_[-1.,-1.,np.zeros(15)]
    v=np.r_[v,np.zeros(6)]
    seed=1420000+tau*100+int(plain)*12000+offset
    rng=np.random.default_rng(seed)
    shape=(reps,size);n=reps*size
    x=np.load(cache/'responseX14_90.npy',mmap_mode='r').reshape(-1,42)
    x=x[rng.choice(len(x),n,replace=False)]
    dt=tau/g.r**2
    def obs(x):
        e,_,s,l,G,_=details(g,x,c,v)
        f=2/(1+np.sqrt(1+2*dt*(G.reshape(-1,14,3)**2).sum(2)))
        drift=(G.reshape(-1,14,3)*f[:,:,None]).reshape(-1,42)
        return e,s,l,drift
    e,s,l,V=obs(x)
    w=np.ones(shape)/size
    burn=int(np.ceil(5200/tau));count=2*int(np.ceil(4800/tau))
    out=[]
    for j in range(-burn,count):
        noise=rng.normal(size=x.shape)
        y=x+dt*V+np.sqrt(dt)*noise
        b,t,m,U=obs(y)
        q=(noise**2).sum(1)
        a=np.minimum(0.,2*(m-l)+.5*(q-((noise+np.sqrt(dt)*(V+U))**2).sum(1)))
        accept=(s==t)&(np.log(rng.random(n))<a)
        eff=(q*accept).reshape(shape).sum(1)/q.reshape(shape).sum(1)
        old=e.copy()
        for p,r in [(e,b),(s,t),(l,m),(V,U),(x,y)]:p[accept]=r[accept]
        x-=g.L*np.rint(x/g.L)
        energy=.5*(old+e)
        clip=6*75*np.sqrt(60/tau)
        delta=np.clip(energy+8520,-clip,clip)
        if j>=-burn//2:
            w*=np.exp(-tau*eff[:,None]*g.n*1e-6*delta.reshape(shape))
            w/=w.sum(1)[:,None]
        ess=1/(size*(w*w).sum(1))
        if j>=0:out.append(np.stack([(w*e.reshape(shape)).sum(1),accept.reshape(shape).mean(1),eff,ess,(abs(energy+8520)>clip).reshape(shape).mean(1)],1))
        for i in np.flatnonzero(ess<.7):
            idx=(np.arange(size)+rng.random())/size
            ii=np.searchsorted(np.cumsum(w[i]),idx)+i*size
            for p in [x,e,s,l,V]:p[i*size:i*size+size]=p[ii]
            w[i]=1./size
    z=np.asarray(out)
    key=('slater' if plain else 'paired')+str(tau)+'_'+str(size)
    ans=dict(seed=seed,burn=burn,count=count,size=size,reps=reps,tau=tau,mean=z.mean((0,1)).tolist(),runs=z[:,:,0].mean(0).tolist(),half=z[:,:,0].reshape(2,-1,reps).mean(1).tolist(),se=se(z[:,:,0].T))
    print(key,np.round(ans['se'],3),np.round(ans['mean'][1:],5),flush=True)
    save(key,ans)
if __name__=='__main__':
    for x in sys.argv[1:]:
        t,n=map(int,x.split('_'))
        project(abs(t),t<0,n)
