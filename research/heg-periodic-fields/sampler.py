import numpy as np, ctypes as ct, glob, sys, time
lib=ct.CDLL('./gas.so')
lib.sample.restype=None
lib.sample.argtypes=[ct.c_int]*3+[ct.c_double,ct.c_void_p]+[ct.c_int]*5+[ct.c_double,ct.c_void_p,ct.c_void_p,ct.c_void_p,ct.c_void_p]
class Gas:
 def __init__(self,n,r):
    self.n=n; self.r=r; self.u=n if n%2 else n//2; self.d=3 if n==14 else 2
    self.L=(n*(4*np.pi/3 if n==14 else np.pi))**(1/self.d)
    self.path=sorted(glob.glob(f'../raw/*/states/*_{n}_P_*_{r}/params.npz'),key=lambda p:(0 if 'spin-ext' in p else 1,len(p)))[0]
    self.z=np.load(self.path)
    self.p=np.concatenate([self.z[k] for k in ('u_par','u_anti','eta_par','eta_anti','p')]).astype(float)
    assert self.p.size==36 and n in [14,21,26,37,42]
 def draw(self,seed=1000,chains=32,burn=800,count=512,thin=4,step=None,x=None,trial=None,spec=None):
    if x is not None: x=np.ascontiguousarray(x,dtype=float).reshape(-1,self.n*self.d);chains=len(x)
    if trial is not None:
        trial=np.ascontiguousarray(trial,dtype=float)
        assert trial.shape==(56,) and not any(t for i,t in enumerate(trial[:-1]) if i>=44 or i%11 not in [0,1,5,6,7])
    if spec is not None:
        spec=np.ascontiguousarray(spec,dtype=float)
        assert self.d==3 and spec.shape==(38,)
    out=np.empty((chains,count,7+self.n*self.d) if x is None else (chains,6+self.n*self.d))
    step=step or .21*(30/self.r)**.25*(14/self.n)**.15
    lib.sample(self.d,self.n,self.u,self.r,self.p.ctypes.data,seed,chains,burn,count,thin,step,None if x is None else x.ctypes.data,out.ctypes.data,None if trial is None else trial.ctypes.data,None if spec is None else spec.ctypes.data)
    return out
 def check(self):
    x=np.load(self.path.replace('params','configs'))['x'].reshape(-1,self.n*self.d)[:2]/self.r
    a=self.draw(x=x)
    h=2e-4;dx=np.eye(x.shape[1])*h
    b,c=[self.draw(x=x[:,None]+s*dx)[:,0].reshape(x.shape) for s in (1,-1)]
    print(self.n,self.r,'FD',abs((b-c)/(2*h)-a[:,6:]).max(),np.sum(b+c-2*a[:,:1],axis=1)/h**2-a[:,2])
if __name__=='__main__':
 for item in sys.argv[2:]:
    n,r=map(int,item.split('_'));g=Gas(n,r);g.check()
    seed=int(sys.argv[1]);t=time.time()
    y=g.draw(seed=seed,count=128 if seed==0 else 2048)
    np.save(f'../banks/{item}_{seed}',y)
    def stats(a):return np.round([a.mean(),a.std(ddof=1)/len(a)**.5],4)
    print(item,round(time.time()-t,2),stats(y[:,-1,6]),stats(y[:,:,5].mean(1)),stats(y[:,:,0].mean(1)),stats((y[:,:,2]+2*y[:,:,3]).mean(1)),flush=True)
