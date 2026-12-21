"""Fit only on the first half of chains. Score the second half including the parent cross term."""
from tangent import *
import spin_patch as pt
def fit(tag):
    x,n,r,e,U=bank(tag);x=np.ascontiguousarray(x);c,w=direction(74);K=5.e5/n/r**2
    a=np.empty((len(x),1+2*n));lib.basis(n,len(x),c,x.ctypes.data,w.ctypes.data,a.ctypes.data)
    for i in [0,1,2]:
        np.testing.assert_allclose(pt.feature(np,x[i].reshape(n,2)),a[i,0],atol=1e-10,rtol=0)
    f=a[:,0].reshape(e.shape);q=(K*np.sum(a[:,1:]**2,1)).reshape(e.shape)
    v=np.zeros_like(f) if U is None else (K*np.sum(U*a[:,1:],1)).reshape(e.shape)
    cut=len(e)//2
    t=pt.refit(e[:cut],f[:cut],q[:cut],v[:cut])
    E,F,Q,V=[u[cut:] for u in (e,f,q,v)]
    w=np.exp(2*t*(F-F.mean()))
    gain=leave(E.mean(1))-leave((w*(E+2*t*V+t*t*Q)).mean(1))/leave(w.mean(1))
    test,ess=pt.tilt(E,F,Q,t,V)
    assert abs(gain[0]-test)<1.e-7
    return dict(t=t,train=cut,score=len(E),gain=jk(gain),ess=ess)
if __name__=='__main__':
    res={t:fit(t) for t in sys.argv[1:]}
    (out/'fit.json').write_text(json.dumps(res,indent=1))
