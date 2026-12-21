"""One cusp-free spin direction in the original coefficient format. Positive t increases effective spin rs."""
from bands import *
from math import comb
lib=ct.CDLL('./stiffness/tangent_native.so')
lib.basis.argtypes=[ct.c_int,ct.c_int,ct.c_double]+3*[ct.c_void_p]
lib.basis.restype=None
def direction(n):
    p=kernel(n);c=p[-1]
    a,b=p[:36].reshape(2,2,9)
    v=a/(2*np.sqrt(30))+b
    w=(v[0]-v[1])/2
    assert abs(c*c*(3*w[0]-c*w[1])+1/3)<1e-9
    w[1:]-=np.array([comb(7,j)*(-1/c)**j for j in range(8)])/(3*c**3)
    assert abs(3*w[0]-c*w[1])<1.e-10
    return c,w
def adjust(parent,r,t):
    c,w=direction(74)
    b=parent.copy();assert abs(c-b[-1]/r)<1e-10
    v=t*np.delete(w,1)/float(r)**np.r_[3,5:12]
    b[:8]+=v;b[8:16]-=v
    return b
def analyze(tag):
    x,n,r,e,_=bank(tag);x=np.ascontiguousarray(x)
    c,w=direction(n)
    def grad(x):
        a=np.empty((len(x),1+2*n));lib.basis(n,len(x),c,x.ctypes.data,w.ctypes.data,a.ctypes.data)
        return a
    u=grad(x);f=u[:,0];k=(u[:,1:]**2).sum(1)*(5.e5/n/r**2)
    h=1e-5;dx=h*np.eye(2*n)
    err=np.max(abs((grad(x[0]+dx)[:,0]-grad(x[0]-dx)[:,0])/(2*h)-u[0,1:]))
    assert err<1.e-6
    b=adjust(base(n,r),r,1.)
    T=np.empty((24,6+n*2))
    targets.native.sample(2,n,n//2,r,b.ctypes.data,0,len(T),0,0,0,0.,x.ctypes.data,T.ctypes.data,None,None)
    o=np.load(cache/(tag+'.npy'),mmap_mode='r')[0,:24,0]
    logerr=np.max(abs(T[:,0]-o-f[:24]))
    assert logerr<1.e-7,logerr
    E=e.ravel();F=f-f.mean()
    def av(v):return leave(v.reshape(e.shape).mean(1))
    def cov(y,z):return av(y*z)-av(y)*av(z)
    g=cov(E,F);m=av(k)+2*(cov(E,F*F)-2*av(F)*g)
    def evaluate(t):
        v=2*t*F;weight=np.exp(v-v.max())
        gain=av(E)-av(weight*(E+t*t*k))/av(weight)
        return dict(gain=jk(gain),ess=float(weight.mean()**2/np.mean(weight**2)),peak=weight.max()/weight.mean())
    res=dict(fd=err,logError=logerr,g=jk(g),h=jk(m),step=jk(-g/m),gain=jk(g*g/m),
            tests={t:evaluate(t) for t in [-10,-6,-4,-2,-1,1,2,4,6,10]})
    print(tag,np.round(res['step'],3),np.round(res['gain'],3),[(t,round(res['tests'][t]['gain'][0],2),round(res['tests'][t]['ess'],2)) for t in [-6,-2,2]],flush=True)
    return res
if __name__=='__main__':
    res={t:analyze(t) for t in sys.argv[1:]}
    (out/'tangent.json').write_text(json.dumps(res,indent=1))
