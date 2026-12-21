"""Exact exponential tilt stationarity and gradient-only transfer checks."""
from factorial import *
import ctypes as ct
lib=ct.CDLL("./stiffness/tangent_native.so")
lib.basis.argtypes=[ct.c_int,ct.c_int,ct.c_double]+[ct.c_void_p]*3
lib.basis.restype=None
from analyze import leave,jk,split_z
import spin_patch as pt
def avg(v):return leave(v.mean(1))
def cov(v,u):return avg(v*u)-avg(v)*avg(u)
def tilted(E,f,Q,C,t):
    L=2*t*f;w=np.exp(L-L.max())
    Z=avg(w);u=E+2*t*C+t*t*Q
    a=avg(w*u)/Z;f0=avg(w*f)/Z
    b=(avg(w*(C+t*Q+f*u))/Z-f0*a)
    return dict(gain=jk(avg(E)-a),grad=jk(b),ess=w.mean()**2/np.mean(w*w),peak=w.max()/w.mean())
def estimate(E,F,Q,C=None,r=30):
    f=F-F.mean()
    if C is None:C=np.zeros_like(f)
    g=cov(E,f)+avg(C)
    m=avg(Q)+2*cov(E,f*f)-4*avg(f)*g+4*avg(C*f)
    res=dict(g=jk(g),energyTerm=jk(cov(E,f)),cross=jk(avg(C)),q=jk(avg(Q)),h=jk(m),
             newton=jk(-g/m),kinetic=jk(-g/avg(Q)),checks=split_z((E-E.mean())*f+C))
    n=len(E)//2
    step=pt.refit(E[:n],f[:n],Q[:n],C[:n])
    def test(t):return tilted(E[n:],f[n:],Q[n:],C[n:],t)
    res.update(train=step,score=test(step),linear=test(-.15*(r-20)),bounded=test(6*(np.sqrt(20/r)-1)))
    # Safeguarded local root for each delete-chain estimator. Very low overlap is reported, never hidden.
    t=-g/m;u=t.copy()
    for _ in range(9):
        L=2*t[:,None,None]*f
        w=np.exp(L-L.max((1,2),keepdims=True))
        w[np.arange(1,len(E)+1),np.arange(len(E))]=0
        w/=w.sum((1,2),keepdims=True)
        def a(v):return (w*v).sum((1,2))
        du=C+t[:,None,None]*Q;z=E+t[:,None,None]*(du+C)
        y=f-a(f)[:,None,None];z=z-a(z)[:,None,None]
        b=a(du+y*z);h=a(Q+4*y*du+2*y*y*z)
        if np.any(h<=0):break
        if np.max(abs(b))<1e-9:break
        t-=np.clip(b/h,-.75,.75)
    if np.max(abs(b))<1e-6 and np.min(h)>0:
        res.update(root=jk(t),atRoot=tilted(E,f,Q,C,t[0]))
    return res
def load_bank(tag):
    if tag in ['star74','direct74','compact74']:
        y=np.load(cache/(tag+'.npy'));U=np.load(cache/('U'+tag+'.npy'));r=30
    elif tag.startswith('bare'):
        y=np.load(cache/(tag+'.npy'));U=None;r=int(tag.split('_')[-1])
    else:
        y=np.load(cache/('mix'+tag+'.npy'));U=None;r=30 if '_' not in tag else int(tag.split('_')[-1])
    E=y[:,:,5];n=(y.shape[-1]-7)//2
    x=np.ascontiguousarray(y[:,:,7:].reshape(-1,n*2))
    c,w=pt.C,pt.W;A=np.empty((len(x),1+2*n));lib.basis(n,len(x),c,x.ctypes.data,w.ctypes.data,A.ctypes.data)
    K=5.e5/n/r**2;f=A[:,0].reshape(E.shape);g=A[:,1:];Q=K*(g*g).sum(1).reshape(E.shape)
    C=K*(g*U).sum(1).reshape(E.shape) if U is not None else np.zeros_like(E)
    return E,f,Q,C,g,x,n,r
def process(tag):
    E,f,Q,C,g,x,n,r=load_bank(tag)
    res=estimate(E,f,Q,C,r);res['r']=r
    if tag in ('star74','direct74','compact74'):
        K=5.e5/n/r**2;U=np.load(cache/('U'+tag+'.npy'))
        c=K*np.sum(U*U,1).reshape(E.shape)
        res.update(basecov=jk(cov(E-c,f)),square=jk(cov(c,f)),proj=jk(avg(C)/avg(Q)))
    print(tag,*[np.round(res[k],3).tolist() for k in ('g','q','newton','kinetic')],np.round(res.get('root',[]),3).tolist(),
         round(res.get('atRoot',{}).get('ess',0),3),flush=True)
    return res
if __name__=='__main__':
    res={t:process(t) for t in sys.argv[1:]}
    (dest/'response.json').write_text(json.dumps(res,indent=1))
