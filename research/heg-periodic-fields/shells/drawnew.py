from solve import feat,gate,old,narrow,diff
import sys
sys.path.insert(0,'melt')
from draw import cache,ct,targets,SimpleNamespace,descr,rh,json,np,Path
import draw
def main():
    n=74;r=30
    params=draw.weights2(n,r)
    par=draw.pack(SimpleNamespace(n=n,u=n//2,d=2,r=r,L=np.sqrt(n*np.pi)),params)
    b=params['base']
    m=json.load(open('melt/data/frozen.json'));w=np.array(m['models']['local'])
    pp=np.r_[par,w[[0,2,4]],-w@m['mu']]
    data=json.load(open('shells/data/direct74.json'));u=np.zeros(26)
    model=data['model']['all']
    u[model['ids']]=model['coef']
    new=np.r_[pp,u,-u@data['mu']]
    s=json.load(open('order/data/compact.json'));oldp=np.r_[pp,s['weight'],-np.dot(s['weight'],s['mu'])]
    def lib(name):
        obj=ct.CDLL(name);obj.sample.argtypes=targets.native.sample.argtypes;obj.sample.restype=None
        return obj
    oldlib=lib('./order/compact.so');newlib=lib('./shells/sampler.so')
    seed=9574030;shape=(16,896)
    def call(lib,params,x=None):
        t=np.empty((*shape,7+n*2) if x is None else (len(x),6+n*2))
        lib.sample(2,n,n//2,r,b.ctypes.data,seed,shape[0] if x is None else len(x),2000,shape[1],6,.21*(14/n)**.15,None if x is None else x.ctypes.data,t.ctypes.data,params.ctypes.data,None)
        return t
    x=np.load(cache/'compact74.npy')[:,:4,7:].reshape(-1,n*2).copy()
    t=call(newlib,new,x);parent=call(lib('./melt/local.so'),pp,x)
    z=np.concatenate([feat(x,2,old),feat(x,2,narrow(2))],1)
    V=z.transpose(0,2,1)@u;W,p=gate(V[:,0]+new[-1],'fifth')
    err=max(abs(t[:,0]-parent[:,0]-.5*np.log(W)))
    ge=abs(t[:,6:]-parent[:,6:]-V[:,1:]*p[:,None]).max()
    print('check',err,ge,flush=True)
    assert max(err,ge)<1.e-8
    y=call(newlib,new)
    print('drawn',rh(y[:,:,0]),descr(y[:,:,5]),flush=True)
    np.save(cache/'star74',y)
    x=y[:,:,7:].reshape(-1,n*2).copy()
    ans=dict(seed=seed,weight=u.tolist(),mu=data['mu'],shape=shape,err=err,grad=ge,energy=descr(y[:,:,5]),logrh=rh(y[:,:,0]),accept=y[:,-1,6].mean())
    for key,l,p in [('compact',oldlib,oldp),('local',lib('./melt/local.so'),pp)]:
        ref0=call(l,p,x)
        wt=np.exp(2*(ref0[:,0]-y[:,:,0].flatten()))
        ref=np.stack([wt,wt*ref0[:,5]],1).reshape(*shape,2)
        trial=np.stack([np.ones(shape),y[:,:,5]],2)
        ans[key]=dict(gain=diff(ref,trial),ess=wt.mean()**2/(wt*wt).mean(),starts=[diff(ref[i::2],trial[i::2]) for i in range(2)],halves=[diff(a,b) for a,b in zip(np.split(ref,2,1),np.split(trial,2,1))])
        print(key,ans[key],flush=True)
        Path('shells/data/draw.json').write_text(json.dumps(ans,indent=1))
if __name__=='__main__':main()
