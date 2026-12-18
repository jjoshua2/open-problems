"""Exploratory 2D Gaussian-source continuation to 3D, after the bounded correction."""
from validate import *
from scipy.optimize import minimize_scalar
from scipy.special import erfc
from itertools import product
libp=ct.CDLL('./profile.so')
def shape(g,x):
    k=2*np.pi/g.L
    t=np.pi*26*50**2/(2*5382.305237705831)*(g.r/50)**1.5
    m=int(6/k)
    assert m<=16
    indices=np.array([v for v in product(range(-m,m+1),repeat=g.d) if v>(0,)*g.d and np.dot(v,v)*k*k<=36],dtype=np.int32)
    q=np.linalg.norm(indices,axis=1)*k
    z=q*q/4
    w=-(1+g.r/20)*t/g.r*(2 if g.d==2 else 3)/g.n/q**(g.d-1)*erfc(2*np.sqrt(t)*q/g.r)*np.exp(-z)*z*(1-2*z/(g.d+4))
    x=np.ascontiguousarray(x).reshape(-1,g.n*g.d)
    out=np.zeros((len(x),1+g.n*g.d))
    libp.waves(ct.c_int(g.d),ct.c_int(g.n),ct.c_double(k),ct.c_int(len(x)),ct.c_void_p(x.ctypes.data),ct.c_int(len(w)),ct.c_void_p(indices.ctypes.data),ct.c_void_p(w.ctypes.data),ct.c_void_p(out.ctypes.data))
    return out
def analyze(item):
    g=Gas(*map(int,item.split('_')))
    y=np.load('../banks/'+item+'_direct.npy')
    x=y[:,:,7:]
    h=shape(g,x)
    dx=np.eye(g.n*g.d)*1.e-5
    fd=(shape(g,x[0,0]+dx)[:,0]-shape(g,x[0,0]-dx)[:,0])/2e-5
    assert np.max(abs(fd-h[0,1:]))<1e-7
    f=h[:,0].reshape(y.shape[:2])
    f=f-f[:12].mean()
    Q=(h[:,1:]**2).sum(1).reshape(f.shape)*5e5/g.n/g.r**2
    def arm(p):
        t=np.tanh(f*p)
        return np.stack([t,Q*(p*(1-t*t))**2],axis=2)
    def obj(p):
        a=arm(p)[:12]
        return np.average(y[:12,:,5]+a[:,:,1],weights=np.exp(2*a[:,:,0]))
    opt=minimize_scalar(obj,bounds=(-2.,2.),method='bounded').x
    ans=dict(scale=opt)
    for name,p in [('fit',opt),('unit',1.)]:
        D=np.stack([arm(0),arm(0),arm(p)],axis=2)
        a,z=assess(g,y[12:],D[12:])
        ans[name]=dict(gain=a['gain'][0],se=a['se'][0],ess=a['weights_ess'][2],start=a['start_z'][0],time=a['time_z'][0])
    print(item,opt,ans['fit']['gain'],ans['fit']['se'],ans['unit']['gain'],flush=True)
    return ans
if __name__=='__main__':
    json.dump({k:analyze(k) for k in ['14_30','14_40','14_60','14_70','14_80','14_90','26_10','26_20','42_20']},open('results/wavelength.json','w'),indent=1)
