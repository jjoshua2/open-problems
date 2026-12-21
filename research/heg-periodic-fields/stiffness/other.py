"""Same physical-space tangent superposed on different parents, including their IBP cross terms."""
from tangent import *
def run(tag):
    x,n,r,e,U=bank(tag);x=np.ascontiguousarray(x)
    c,w=direction(74);assert c<=np.sqrt(np.pi*n)/2+1e-10
    u=np.empty((len(x),1+2*n));lib.basis(n,len(x),c,x.ctypes.data,w.ctypes.data,u.ctypes.data)
    K=5e5/n/r**2;f=u[:,0];k=(u[:,1:]**2).sum(1)*K;E=e.ravel()
    v=K*np.sum(U*u[:,1:],1) if U is not None else np.zeros(len(x))
    def av(a):return leave(a.reshape(e.shape).mean(1))
    def cov(a,b):return av(a*b)-av(a)*av(b)
    def step(t):
        l=2*t*(f-f.mean());wt=np.exp(l-l.max())
        return dict(gain=jk(av(E)-av(wt*(E+2*t*v+t*t*k))/av(wt)),ess=wt.mean()**2/np.mean(wt**2))
    b=cov(E,f)+av(v);s=f-f.mean()
    g=av(k)+2*(cov(E,s*s)-2*av(s)*b+2*av(s*v))
    res=dict(opt=jk(-b/g),tests={t:step(t) for t in [-1.5,-.75,-.25,.25,.75,1.5]})
    print(tag,res['opt'],res['tests'][-1.5],flush=True)
    return res
if __name__=='__main__':
    v={t:run(t) for t in ['star74','compact74','direct74','panel42_30','panel26_30','fresh26']}
    (out/'other.json').write_text(json.dumps(v,indent=1))
