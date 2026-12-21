"""Fresh repeat of a fixed radial and projected quadrupole step on the complete 74/30 model."""
from stationary import *
from features import feat,old
import draw
from types import SimpleNamespace
def run():
    n,r=74,30
    params=draw.weights2(n,r)
    par=draw.pack(SimpleNamespace(n=n,u=n//2,d=2,r=r,L=np.sqrt(n*np.pi)),params)
    b=params['base']
    m=json.load(open('melt/data/frozen.json'));w=np.array(m['models']['local'])
    c=json.load(open('shells/data/draw.json'));u=np.array(c['weight'])
    q=np.r_[par,w[[0,2,4]],-w@m['mu'],u,-u@c['mu']]
    obj=ct.CDLL('./shells/sampler.so');obj.sample.argtypes=targets.native.sample.argtypes;obj.sample.restype=None
    seed=33000074;h=(24,1024);y=np.empty((*h,7+n*2))
    obj.sample(2,n,n//2,r,b.ctypes.data,seed,h[0],3000,h[1],6,.21*(14/n)**.15,None,y.ctypes.data,q.ctypes.data,None)
    print('fresh',descr(y[:,:,5]),flush=True)
    fit=json.load(open('origins/data/residual.json'))['star74'];t=fit['t'];alpha=fit['alpha'];step=fit['orthogonal']['step']
    # Center on the original training chains.
    train=np.load(cache/'star74.npy');x0=np.ascontiguousarray(train[:len(train)//2,:,7:].reshape(-1,148))
    def basis(x):
        f=np.empty((len(x),149));lib.basis(n,len(x),pt.C,x.ctypes.data,pt.W.ctypes.data,f.ctypes.data)
        p=np.vstack([feat(x[i:i+144],2,old)[:,11].copy() for i in range(0,len(x),144)])
        return f,p-alpha*f
    center=basis(x0)[1][:,0].mean()
    x=np.ascontiguousarray(y[:,:,7:].reshape(-1,148))
    f,p=basis(x)
    def evals(fn,a):
        z=np.empty((len(x),6+2*n))
        fn.sample(2,n,n//2,r,b.ctypes.data,0,len(x),0,0,0,0.,x.ctypes.data,z.ctypes.data,a,None)
        return z
    A=evals(obj,q.ctypes.data);B=evals(targets.native,None);K=5e5/n/r**2
    np.testing.assert_allclose(A[:,0],y[:,:,0].ravel(),atol=1e-7,rtol=0)
    def val(a,v):
        z=v*(p[:,0]-center)
        l=a*(f[:,0]-f[:,0].mean())+np.arcsinh(z)
        g=A[:,6:]-B[:,6:]+a*f[:,1:]+v*p[:,1:]/np.sqrt(1+z*z)[:,None]
        E=B[:,5]+K*np.sum(g*g,1);W=np.exp(2*l)
        def av(z):return leave(z.reshape(h).mean(1))
        return av(W*E)/av(W),W.mean()**2/np.mean(W*W)
    base=val(0.,0.)[0];rad=val(t,0.)[0];Z,ess=val(t,step)
    np.testing.assert_allclose(base,leave(y[:,:,5].mean(1)),atol=1e-7,rtol=0)
    ans=dict(seed=seed,h=h,t=t,alpha=alpha,step=step,center=center,draw=descr(y[:,:,5]),logrh=rh(y[:,:,0]),
             radial=jk(base-rad),extra=jk(rad-Z),total=jk(base-Z),ess=ess)
    print(ans,flush=True);(dest/'repeatstar.json').write_text(json.dumps(ans,indent=1))
if __name__=='__main__':run()
