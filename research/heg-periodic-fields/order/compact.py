from four import *
def run():
    n=74;r=30
    par=draw.pack(SimpleNamespace(n=n,u=n//2,d=2,r=r,L=np.sqrt(n*np.pi)),draw.weights2(n,r))
    b=draw.weights2(n,r)['base']
    m=json.load(open('melt/data/frozen.json'));w=np.array(m['models']['local'])
    pp=np.r_[par,w[[0,2,4]],-w@m['mu']]
    u=np.array([-.0015,-.009])
    mu=np.array(json.load(open(dest/'fourdirect74.json'))['mu'][:2])
    new=np.r_[pp,u,-u@mu]
    def library(name):
        lib=ct.CDLL(name)
        lib.sample.argtypes=targets.native.sample.argtypes;lib.sample.restype=None
        return lib
    oldlib=library('./melt/local.so');newlib=library('./order/compact.so')
    seed=9474030;shape=(16,1024)
    def call(lib,params,x=None):
        t=np.empty((*shape,7+n*2) if x is None else (len(x),6+n*2))
        lib.sample(2,n,n//2,r,b.ctypes.data,seed,shape[0] if x is None else len(x),2000,shape[1],6,.21*(14/n)**.15,None if x is None else x.ctypes.data,t.ctypes.data,params.ctypes.data,None)
        return t
    x=np.load(cache/'hold74_30.npy')[:,:4,7:].reshape(-1,n*2).copy()
    t=call(newlib,new,x);old=call(oldlib,pp,x)
    z=feat(x)[:,:2];V=z.transpose(0,2,1)@u;v=V[:,0]-mu@u
    W=1+2*v+2*v*v
    err=max(abs(t[:,0]-old[:,0]-.5*np.log(W)))
    ge=abs(t[:,6:]-old[:,6:]-V[:,1:]*((1+2*v)/W)[:,None]).max()
    print('check',err,ge,flush=True)
    assert max(err,ge)<1.e-8
    y=call(newlib,new)
    print('drawn',rh(y[:,:,0]),descr(y[:,:,5]),flush=True)
    np.save(cache/'compact74',y)
    x=y[:,:,7:].reshape(-1,n*2).copy()
    ans=dict(seed=seed,weight=u.tolist(),mu=mu.tolist(),shape=shape,err=err,grad=ge,energy=descr(y[:,:,5]),logrh=rh(y[:,:,0]),accept=y[:,-1,6].mean())
    for key,l,p in [('local',oldlib,pp),('base',targets.native,par)]:
        old=call(l,p,x)
        wt=np.exp(2*(old[:,0]-y[:,:,0].flatten()))
        ref=np.stack([wt,wt*old[:,5]],1).reshape(*shape,2)
        trial=np.stack([np.ones(shape),y[:,:,5]],2)
        ans[key]=dict(gain=pair(ref,trial),ess=wt.mean()**2/(wt*wt).mean(),starts=[pair(ref[i::2],trial[i::2]) for i in range(2)],halves=[pair(a,b) for a,b in zip(np.split(ref,2,1),np.split(trial,2,1))])
        print(key,ans[key],flush=True)
        (dest/'compact.json').write_text(json.dumps(ans,indent=1))
if __name__=='__main__':run()
