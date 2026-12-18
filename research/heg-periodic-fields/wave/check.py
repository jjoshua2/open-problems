"""Independent CPU probes following qrec_verify/continuum.py at c2c1d66."""
from common import *
lib=ct.CDLL('./wave/value.so')
I,P,R=ct.c_int,ct.c_void_p,ct.c_double
lib.fast.argtypes=[I,I,I,R,P,I,P,P,I,P,P]
lib.walk.argtypes=[R,P,I,P,P,I,I,I,I,I,P,P]
lib.fast.restype=lib.walk.restype=None
def old3(r):
    t=forecast(14,r)['primary'] if r in [40,70,90] else source(14,r)
    z=np.zeros((4,8))
    z[:,:5]=t[:-1].reshape(5,11)[:4][:,[0,1,5,6,7]]
    return np.r_[z.ravel(),t[-1]]
class Fast:
 def __init__(self,g,c,o,s):
    self.g=g;self.p=g.p if len(g.p)==41 else np.r_[g.p,np.zeros(4),g.L*g.r/2]
    self.c=np.r_[c[:32],np.zeros(8),c[-1]] if len(c)==33 else c
    self.s=s
    assert o not in [7,8] or (g.d==3 and s is not None)
    if o==8:assert s.shape==(12,) and s.flags.c_contiguous and s.dtype==float
    assert self.c.shape==((88,) if o in [7,8] else (41,)) and self.c.flags.c_contiguous and self.c.dtype==float
    assert g.n<=116 and (g.d==2 or (g.d==3 and g.n==14))
    self.args=(float(g.r),self.p.ctypes.data,o,self.c.ctypes.data,None if s is None else s.ctypes.data)
 def __call__(self,x):
    g=self.g
    x=np.ascontiguousarray(x,dtype=float).reshape(-1,g.n*g.d)
    v=np.empty(len(x))
    lib.fast(g.d,g.n,g.u,*self.args,len(x),x.ctypes.data,v.ctypes.data)
    return v
 def walk(self,seed,chains=128,burn=2000,thin=14,count=512):
    assert self.g.d==3 and burn%50==0
    x=np.empty((chains,count,42));t=np.zeros(2)
    lib.walk(*self.args,seed,chains,burn,thin,count,x.ctypes.data,t.ctypes.data)
    return x,t
def compression(fn,x,seed):
    g=fn.g
    m,k=x.shape[:2];n=g.n;d=g.d
    x=x.reshape(m*k,n,d)
    f=(x/g.L)%1.
    rng=np.random.default_rng([seed,197])
    a=fn(x)
    assert np.isfinite(a).all()
    cap=np.log(20*len(a))+20
    slack=np.sqrt(np.log(60/1e-6)/(2*m))
    limits=np.exp(-np.array([2.,5.,10.]))+slack
    tests={}
    def test(name,z,j):
        v=2*(fn(z)-a)+j
        freq=(v[:,None]>=[2,5,10]).mean(0)
        tests[name]=dict(worst=v.max(),freq=freq.tolist(),ok=bool(np.isfinite(v).all() and v.max()<=cap and np.all(freq<=limits)))
    for t in [.98,.9,.7,.5]:test(f'global_{t}',(.5+t*(f-.5))*g.L,n*d*np.log(t))
    for l in range(8):
        i,j=rng.choice(n,2,replace=False)
        v=f[:,i]-f[:,j];v-=np.round(v)
        for t in [.5,.1]:
            y=x.copy();y[:,i]=x[:,j]+t*g.L*v
            test(f'pair{l}_{i}_{j}_{t}',y,d*np.log(t))
    return dict(limits=limits.tolist(),cap=cap,chains=m,per_chain=k,worst=max(v['worst'] for v in tests.values()),ok=all(v['ok'] for v in tests.values()),tests=tests)
def main(item):
    g,c,o,s=init(item)
    fn=Fast(g,c,o,s)
    y=np.load(cache/f'wave{item}.npy')
    x=y[:,np.linspace(0,y.shape[1]-1,32).astype(int)]
    err=abs(fn(x[:,:,7:])-x[:,:,0].flatten()).max()
    assert err<1e-7,err
    t=time.time()
    a=compression(fn,x[:,:,7:],331000)
    a.update(energy=se(y[:,:,5]),rhat=[rhat(y[:,:,i]) for i in [0,5]],logerr=err)
    print(item,round(time.time()-t,1),err,a['ok'],a['worst'],flush=True)
    save('probe_'+item,a)
if __name__=='__main__':
    for item in sys.argv[1:]:main(item)
