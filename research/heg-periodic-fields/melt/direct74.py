from hold import *
lib=ct.CDLL('./melt/local.so')
lib.sample.argtypes=targets.native.sample.argtypes
lib.sample.restype=None
m=json.load(open(rootm/'frozen.json'))
w=np.asarray(m['models']['local'])
pp=np.r_[par,w[[0,2,4]],-w@m['mu']]
seed=8214030
shape=(16,1152)
def sample(x=None):
    t=np.empty((*shape,7+n*2) if x is None else (len(x),6+n*2))
    lib.sample(2,n,n//2,r,b.ctypes.data,seed,shape[0] if x is None else len(x),2200,shape[1],6,.21*(14/n)**.15,None if x is None else x.ctypes.data,t.ctypes.data,pp.ctypes.data,None)
    return t
def base(x):
    a=np.empty((len(x),6+n*2))
    targets.native.sample(2,n,n//2,r,b.ctypes.data,0,len(x),0,0,0,0.,x.ctypes.data,a.ctypes.data,par.ctypes.data,None)
    return a
x=np.load(cache/'hold74_30.npy')[:,:2,7:].reshape(-1,n,2).copy()
a=sample(x);u=base(x)
F,G,_=features(x,True)
v=(F-m['mu'])@w
W=1+2*v+2*v*v
err=max(abs(a[:,0]-u[:,0]-.5*np.log(W)))
dg=np.einsum('i,bij->bj',w,G)*((1+2*v)/W)[:,None]
ge=abs(a[:,6:]-u[:,6:]-dg).max()
print(err,ge,flush=True)
assert max(err,ge)<1e-7
y=sample()
np.save(cache/'direct74',y)
print('drawn',rh(y[:,:,0]),flush=True)
u=base(y[:,:,7:].reshape(-1,n,2).copy())
wt=np.exp(2*(u[:,0]-y[:,:,0].ravel()))
ref=np.stack([wt,wt*u[:,5]],1).reshape(*shape,2)
trial=np.stack([np.ones(shape),y[:,:,5]],2)
ans=dict(seed=seed,err=err,grad=ge,energy=descr(y[:,:,5]),logrh=rh(y[:,:,0]),accept=y[:,-1,6].mean(),gain=pair(ref,trial),ess=wt.mean()**2/(wt*wt).mean(),starts=[pair(ref[i::2],trial[i::2]) for i in range(2)],halves=[pair(x,z) for x,z in zip(np.split(ref,2,1),np.split(trial,2,1))])
print(ans)
(rootm/'direct74.json').write_text(json.dumps(ans,indent=1))
