"""Original subtraction diagnostic only. Use stable.py for all direct energies."""
from learn import *
libn.simulate.argtypes=[I,R,P,P,P,P,I,I,I,I,I,P,P]
libn.simulate.restype=None
def weights(item,key='joint'):
    return np.array(json.load(open(dest/f'fit{item}.json'))['models'][key]['c'])
class Model:
    def __init__(self,g,v,field=None,fused=False):
        self.sim=libn.simulate
        if fused:
            self.sim=ct.CDLL("./nodes/fused.so").simulate
            self.sim.argtypes=libn.simulate.argtypes;self.sim.restype=None
        self.g=g;self.v=np.ascontiguousarray(v,dtype=float)
        assert g.n in [14,26] and self.v.shape==(17,)
        if field is None:field=getj(g)
        self.p=np.r_[g.p,np.zeros(4),g.L*g.r/2]
        self.c=np.r_[np.zeros(41),field[:44],0.,0.,field[-1]] if g.d==3 else field
        self.s=field[44:56].copy() if g.d==3 else None
        self.args=(g.n,g.r,self.p.ctypes.data,self.c.ctypes.data,None if self.s is None else self.s.ctypes.data,self.v.ctypes.data)
    def __call__(self,x):
        x=np.ascontiguousarray(x,dtype=float).reshape(-1,self.g.n*self.g.d)
        z=np.empty(len(x))
        self.sim(*self.args,-1,0,0,0,len(x),x.ctypes.data,z.ctypes.data)
        return z
    def sample(self,seed,chains=64,count=1536):
        x=np.zeros((chains,count,self.g.n*self.g.d))
        t=np.zeros(2)
        self.sim(*self.args,seed,chains,2000,14,count,x.ctypes.data,t.ctypes.data)
        return x,t
def actual(g,x,v):
    t=ref(g,x)
    a=det(g,x,[zero,v])
    w=a[:,1,3:]-a[:,0,3:]
    K=5e5/g.n/g.r**2
    G=t[:,4:]+w
    e=t[:,0]-K*(a[:,1,2]-a[:,0,2]+((G+t[:,4:])*w).sum(1))
    kin=t[:,3]*1e6/g.n/g.r+K*(G*G).sum(1)
    l=a[:,1,0]-a[:,0,0]
    return np.column_stack([e,t[:,0],t[:,1]+l,l,kin,a[:,1,1]*a[:,0,1],G])
def confirm(item):
    g=Gas(*map(int,item.split('_')))
    v=weights(item);fn=Model(g,v)
    seed=910000+g.n*1000+g.r*10
    z=samples(g)[:16,0].copy()
    err=max(abs(fn(z)-actual(g,z,v)[:,2]))
    print(item,'parity',err,flush=True)
    assert err<1e-7
    x,t=fn.sample(seed)
    np.save(cache/f'nwalk{item}',x)
    print(item,'drawn',t,flush=True)
    H=x.shape[:2]
    a=actual(g,x,v)
    np.save(cache/f'nenergy{item}',a)
    e,b,l,d,kin,sgn=a[:,:6].T
    w=np.exp(-2*d)
    gain=pair(np.stack([w,w*b],1).reshape(*H,2),np.stack([np.ones_like(e),e],1).reshape(*H,2))
    ans=dict(seed=seed,parity=err,step=t[0],accept=t[1],local=descr(e.reshape(H)),kinetic_gap=se((e-kin).reshape(H)),log_rhat=rh(l.reshape(H)),gain=gain,ess=w.mean()**2/(w*w).mean(),max_weight=w.max(),share=w.reshape(H).sum(1).max()/w.sum(),flips=int((sgn<0).sum()))
    print(item,ans,flush=True)
    ans['compression']=compression(fn,x[:,::48],seed)
    y=np.random.default_rng(394011).uniform(-g.L/2,g.L/2,(2048,g.d*g.n))
    for k,f in [('old',Model(g,zero)),('new',fn)]:
        z=2*(f(.85*y)-f(y))+g.n*g.d*np.log(.85)
        ans[k]=dict(positive=int((z>0).sum()),max=z.max())
    store('check'+item,ans)
if __name__=='__main__':
    for item in sys.argv[1:]:confirm(item)
