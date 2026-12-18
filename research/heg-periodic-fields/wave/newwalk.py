from cubic import *
def trial(g,x,v):
    def inner(a):
        z=terms(g,a).transpose(0,2,1)@v[:-1]
        t=z[:,0]+v[-1];f=1+(t/1.5)**6
        z[:,0]=t*f**(-1/6);z[:,1:]*=f[:,None]**(-7/6)
        return z
    return np.vstack([inner(q) for q in chunks(x.reshape(-1,42),1024)])
def main(long=False):
    g,c,o,s=init('14_90')
    a=Fast(g,c,o,s)
    v=np.array(json.load(open(out/'residual_14_90.json'))['linearize'])
    fn=Fast(g,np.r_[a.c,v],7,s)
    x=np.load(cache/'wave14_90.npy')[:,0,7:]
    err=abs(fn(x)-a(x)-trial(g,x,v)[:,0]).max()
    print('parity',err,flush=True)
    assert err<1e-8
    seed=471000 if long else 461000
    x,t=fn.walk(seed,count=1536 if long else 512)
    np.save(cache/f'rw{seed}',x)
    print('drawn',t,flush=True)
    panel=compression(fn,x[:,np.linspace(0,x.shape[1]-1,32).astype(int)],seed)
    y=g.draw(x=x,spec=s)
    z=layer(g,c,o,x)
    K=5e5/g.r**2/g.n
    np.save(cache/f'ref{seed}',y)
    ref=y[:,5]-K*(z[:,1]+((2*y[:,6:]+z[:,2:])*z[:,2:]).sum(1))
    u=trial(g,x,v)
    logs=(y[:,0]+z[:,0]+u[:,0]).reshape(x.shape[:2])
    energy=(ref+K*(u[:,1:]**2).sum(1)).reshape(x.shape[:2])
    w=np.exp(-2*u[:,0]).reshape(x.shape[:2])
    a=np.stack([w,w*ref.reshape(w.shape),energy,np.ones_like(w)],2).sum(1)
    def gain(q):return q[...,1]/q[...,0]-q[...,2]/q[...,3]
    jk=gain(a.sum(0)-a)
    pair=[gain(a.sum(0)),jk.std()*np.sqrt(len(jk)-1)]
    ans=dict(energy=descr(energy),log_rhat=rh(logs),err=err,step=t[0],accept=t[1],pair=pair,ess=w.mean()**2/(w*w).mean(),compression=panel)
    print(ans['energy'],pair,ans['log_rhat'],panel['ok'],flush=True)
    save('residual_long' if long else 'residual_direct',ans)
if __name__=='__main__':main('--long' in sys.argv)
