"""Assemble real and reciprocal radial features for the published extended states."""
from scan import *
from itertools import product
from types import SimpleNamespace
import base
root=Path('spinfit/data')
def put(tag,z):
    (root/(tag+'.json')).write_text(json.dumps(z,indent=1,allow_nan=False,default=lambda x:x.tolist())+'\n')
def get(tag):return json.loads((root/(tag+'.json')).read_text())
modes=ct.CDLL('./spinfit/modes.so')
modes.channels.argtypes=[I,I,I,I,I,D,V,V,V];modes.channels.restype=None
specs=dict(P05=[2.5,0,.05,0],P30=[2.5,0,.30,0],P50=[2.5,0,.50,0],B30=[1.5,0,.30,0],B50=[1.5,0,.50,0],
           D05=[2.5,1.5,.05,0],D30=[2.5,1.5,.30,0],D45=[2.5,1.5,.45,0],D50=[2.5,1.5,.50,0],D15=[1.5,1.5,.50,0],
           S05=[2.5,0,.05,1],S30=[2.5,0,.30,1],S50=[2.5,0,.50,1],SD50=[2.5,1.5,.5,1])
def initcase(id):
    n=54 if id=='B90' else int(id[1:]);d=3 if n==54 else 2;r=90 if d==3 else 30
    k=2*np.pi/(n*(np.pi if d==2 else 4*np.pi/3))**(1/d)
    u=np.array([t for t in product(range(-20,21),repeat=d) if t>(0,)*d and np.linalg.norm(t)*k<5.6])
    z=(u*u).sum(1);q=k*np.sqrt(z);j=np.searchsorted(np.unique(z),z)
    group=np.where(j<16,j,16+(q/.24).astype(int))+(q>=4.5)*100
    _,h=np.unique(group,return_inverse=True);nb=h.max()+1
    F=np.zeros((len(u),4),np.int32);F[:,:d]=u;F[:,3]=h
    bands=[np.unique(z[h==i]).tolist() for i in range(nb)]
    qs=np.array([q[h==i].max() for i in range(nb)]);l=sum(qs<4.5)
    raw={k:31+i for i,k in enumerate(specs)}
    c0=31+len(specs);C=np.arange(c0,c0+nb);S=C+nb;size=int(S[-1]+1)
    tag='DsoftB90repeat' if d==3 else 'extended'+id
    p=np.array(readout(tag)['params']);ref='D45' if d==3 else 'P05'
    t=np.zeros(size);t[:31]=np.r_[p[-36:-6],p[-5]];t[raw[ref]]=p[-4];offset=p[-6]
    if d==2:
        m=readout('models'+id);assert m['bands']==bands[:l]
        t[C[:l]]=m['models']['all']['t'][32:]
    def source(x):
        x=np.ascontiguousarray(x.reshape(-1,n*d),float);y=np.empty((len(x),nb*2,n*d+1))
        modes.channels(d,n,len(x),len(F),nb,k,F.ctypes.data,x.ctypes.data,y.ctypes.data)
        return np.concatenate([channel(x,d,n,False),radial(x,d,n,list(specs.values())),y],1)
    return SimpleNamespace(**locals())
def cachecase(id):
    tic=time.time();a=initcase(id);y=bank(a.tag)
    x=y[:,:,7:].reshape(-1,a.d*a.n);v=x[0];u=np.random.default_rng(3800).normal(size=v.shape)
    h=1.e-5;z=a.source(np.stack([v,v+h*u,v-h*u]))
    fd=np.max(abs((z[1,:,0]-z[2,:,0])/(2*h)-z[0,:,1:]@u));assert fd<2.e-5
    aa=np.exp(1j*v.reshape(a.n,a.d)@(a.k*a.u.T))
    ss=(abs(np.r_[np.ones(a.n//2),-np.ones(a.n//2)]@aa)**2/a.n-1)
    diff=abs(z[0,a.S,0]-np.bincount(a.F[:,3],weights=ss)).max();assert diff<1.e-9
    K=5.e5/(a.n*a.r**2);dim=a.size
    g=np.lib.format.open_memmap(cache/('metric'+id+'.npy'),mode='w+',dtype=float,shape=(len(x),dim,dim))
    f=np.empty((len(x),dim))
    for i in range(0,len(x),80):
        z=a.source(x[i:i+80]);f[i:i+80]=z[:,:,0];b=z[:,:,1:]
        g[i:i+80]=K*(b@b.transpose(0,2,1))
    g.flush();np.save(cache/('raw'+id),f)
    put('features'+id,dict(dim=dim,fd=fd,fourier=diff,bands=a.bands,qmax=a.qs,halfWaves=len(a.F),used=sum(a.F[:,3]<a.l),n=a.n,d=a.d))
    print(id,'size',dim,'seconds',round(time.time()-tic,2),flush=True)
def dataset(a):
    y=bank(a.tag)
    return y[:,:,5],bank('raw'+a.id).reshape(*y.shape[:2],-1),bank('metric'+a.id).reshape(*y.shape[:2],a.size,a.size)
if __name__=='__main__':
    for id in sys.argv[1:]:cachecase(id)
