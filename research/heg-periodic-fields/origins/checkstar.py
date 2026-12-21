"""Check the portable combined log and gradients and probe uniform compression."""
from stationary import *
from features import feat,old
import draw
from types import SimpleNamespace
sys.path.insert(0,'.')
from origins.star_patch import correction,make
def run():
    n=74;r=30;L=np.sqrt(n*np.pi);params=draw.weights2(n,r)
    par=draw.pack(SimpleNamespace(n=n,u=n//2,d=2,r=r,L=L),params)
    b=params['base']
    m=json.load(open('melt/data/frozen.json'));w=np.array(m['models']['local'])
    c=json.load(open('shells/data/draw.json'));u=np.array(c['weight'])
    q=np.r_[par,w[[0,2,4]],-w@m['mu'],u,-u@c['mu']]
    obj=ct.CDLL('./shells/sampler.so');obj.sample.argtypes=targets.native.sample.argtypes;obj.sample.restype=None
    info=json.load(open('origins/data/repeatstar.json'))
    def native(x):
        x=np.ascontiguousarray(x);N=len(x);z=np.empty((N,6+2*n))
        obj.sample(2,n,n//2,r,b.ctypes.data,0,N,0,0,0,0.,x.ctypes.data,z.ctypes.data,q.ctypes.data,None)
        f=np.empty((N,149));lib.basis(n,N,pt.C,x.ctypes.data,pt.W.ctypes.data,f.ctypes.data)
        p=np.vstack([feat(x[i:i+128],2,old)[:,11].copy() for i in range(0,N,128)])
        h=info['step']*(p-info['alpha']*f);h[:,0]-=info['step']*info['center']
        g=info['t']*f[:,1:]+h[:,1:]/np.hypot(1,h[:,:1])
        return np.stack([z[:,0],z[:,0]+info['t']*f[:,0]+np.arcsinh(h[:,0])],1),g,z[:,1]
    x=np.load(cache/'star74.npy')[:,0,7:].copy()
    a,g,s=native(x);fun=make();p=dict(np.load('shells/star74_30.npz'))
    v=np.asarray([fun(p,t*30) for t in x]);err=float(max(abs(v[:,1]-a[:,1])))
    assert np.array_equal(s,v[:,0]) and err<1e-7
    def val(dx):return correction(np,(x[0]+dx).reshape(n,2))
    h=2e-5;d=np.array([(val(z)-val(-z))/(2*h) for z in h*np.eye(2*n)])
    grad=max(abs(d-g[0]));assert grad<1e-7
    x=np.random.default_rng(74850001).uniform(-L/2,L/2,(1024,n*2));a=native(x)[0];out={}
    for ratio in [.14,.50,.85]:
        z=2*(native(x*ratio)[0]-a)+2*n*np.log(ratio)
        out[ratio]=dict(worst=z.max(0).tolist(),positive=(z>0).sum(0).tolist(),added=int(((z[:,1]>0)&(z[:,0]<=0)).sum()))
    res=dict(log=err,grad=grad,compression=out)
    print(res);(dest/'checkstar.json').write_text(json.dumps(res,indent=1))
if __name__=='__main__':run()
