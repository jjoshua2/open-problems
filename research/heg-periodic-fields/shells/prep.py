import sys
sys.path.insert(0,'melt')
from draw import *
import draw
dest=Path('order/data')
def data(tag):
    y=np.load(cache/(tag+'.npy'));n=(y.shape[2]-7)//2;r=20 if tag.endswith('_20') else 30
    p=draw.weights2(n,r);g=SimpleNamespace(n=n,u=n//2,d=2,r=r,L=np.sqrt(n*np.pi))
    par=draw.pack(g,p);base=p['base']
    lib=targets.native
    if tag in ('direct74','compact74','star74'):
        lib=ct.CDLL('./melt/local.so');lib.sample.argtypes=targets.native.sample.argtypes;lib.sample.restype=None
        m=json.load(open('melt/data/frozen.json'));w=np.array(m['models']['local'])
        par=np.r_[par,w[[0,2,4]],-w@m['mu']]
    if tag=='compact74':
        lib=ct.CDLL('./order/compact.so');lib.sample.argtypes=targets.native.sample.argtypes;lib.sample.restype=None
        d=json.load(open(dest/'compact.json'));u=np.array(d['weight']);par=np.r_[par,u,-u@d['mu']]
    if tag=='star74':
        lib=ct.CDLL('./shells/sampler.so');lib.sample.argtypes=targets.native.sample.argtypes;lib.sample.restype=None
        d=json.load(open('shells/data/draw.json'));u=np.array(d['weight']);par=np.r_[par,u,-u@d['mu']]
    X=y[:,:,7:].reshape(-1,n*2).copy()
    def grad(lib,trial):
        a=np.empty((len(X),6+2*n))
        lib.sample(2,n,n//2,r,base.ctypes.data,0,len(X),0,0,0,0.,X.ctypes.data,a.ctypes.data,trial,None)
        return a
    t=grad(lib,par.ctypes.data);b=grad(targets.native,None)
    np.testing.assert_allclose(t[:,0],y[:,:,0].ravel(),atol=1e-7,rtol=0)
    K=5e5/n/r**2;U=t[:,6:]-b[:,6:]
    np.testing.assert_allclose(t[:,5],b[:,5]+K*(U*U).sum(1),rtol=0,atol=1.e-6)
    np.save(cache/('U'+tag),U)
    print(tag,U.shape,flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:data(tag)
