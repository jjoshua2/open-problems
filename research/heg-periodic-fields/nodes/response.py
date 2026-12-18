"""Independent target walk after one amplitude response to moving the nodes."""
from export import portable as moving
from stable import *
from hashlib import sha256
def test(item):
    g=Gas(*map(int,item.split('_')))
    v=weights(item)
    c=np.asarray(json.load(open(dest/f'relax{item}.json'))['v'])
    fn=Model(g,v,field=c)
    seed=1020000+1000*g.n+g.r
    x,t=fn.sample(seed,chains=48,count=2048)
    h=x.shape[:2]
    a=direct(g,x,v,field=c)
    np.save(cache/f'responseX{item}',x)
    np.save(cache/f'responseA{item}',a)
    refv=getj(g)
    def correction(w):return calc(g,x,w) if g.d==3 else layer(g,w,6,x)
    d=correction(refv)-correction(c)
    e,b,l,dlog,kin,sgn=a[:,:6].T
    K=5e5/g.n/g.r**2
    def compare(z,energy):
        w=np.exp(2*z)
        gain=pair(np.stack([w,w*energy],1).reshape(*h,2),np.stack([np.ones_like(e),e],1).reshape(*h,2))
        return dict(gain=gain,ess=w.mean()**2/(w*w).mean(),share=w.reshape(h).sum(1).max()/w.sum())
    cost=K*(d[:,2:]**2).sum(1)
    ans=dict(seed=seed,step=t[0],accept=t[1],local=descr(e.reshape(h)),log_rhat=rh(l.reshape(h)),kinetic_gap=se((e-kin).reshape(h)),response=compare(d[:,0],e+cost),total=compare(d[:,0]-dlog,b+cost))
    file=dest.parent/f'response-{item}.npz'
    np.savez(file,base=g.p,field=c,node=v)
    p=dict(np.load(file))
    f=moving.make(dict(model=f'HEG{g.d}D',lattice='sc' if g.d==3 else 'square',params=dict(rs=g.r,N_up=g.u,N_dn=g.u)))
    ans['sha256']=sha256(file.read_bytes()).hexdigest()
    ref=np.array([f(p,g.r*y)[1] for y in x[:,0]])
    ans['err']=max(abs(ref-l.reshape(h)[:,0]).max(),abs(ref-fn(x[:,0])).max())
    assert ans['err']<1e-7
    print(item,ans,flush=True)
    ans['compression']=compression(fn,x[:,::64],seed)
    u=np.random.default_rng(394011).uniform(-g.L/2,g.L/2,(2048,g.d*g.n))
    z=2*(fn(.85*u)-fn(u))+g.n*g.d*np.log(.85)
    ans['uniform']=dict(positive=int((z>0).sum()),max=z.max())
    store('response'+item,ans)
if __name__=='__main__':
    for q in sys.argv[1:]:test(q)
