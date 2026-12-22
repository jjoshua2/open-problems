"""Total-spin projection of a spiral on top of a polarized spatial wavefunction."""
from magnon import *
from scipy.special import roots_jacobi,gammaln
singles=ct.CDLL('./spinsector/su2.so').singles
singles.argtypes=[I,I,V,V,V,V,I,V,V];singles.restype=None
def angular(n,exact):
    if exact:
        a,w=roots_jacobi(n//4+1,0,-.5)
        a=np.sqrt((1+a)/2);w=w/w.sum();nf=n//2+1
    else:
        a,w=np.polynomial.legendre.leggauss(16)
        a=1-(1-a)*24/n;w*=24/n;nf=12
    phi=(np.arange(nf)+.01)*np.pi/nf
    a,b=np.meshgrid(a,phi);d=np.sqrt(1-a*a)
    return np.stack([a,d*np.sin(b),d*np.cos(b),np.tile(w/nf,(nf,1))],-1).reshape(-1,4)
def evaluate(x,L,q,t,exact=False):
    n=x.shape[-1]//2;x=np.ascontiguousarray(x);out=np.empty((*x.shape[:-1],3))
    g=angular(n,exact);args=[np.ascontiguousarray(v,float) for v in [L,q,t,x]]
    singles(n,x.size//(2*n),*(v.ctypes.data for v in args),len(g),g.ctypes.data,out.ctypes.data)
    out[...,:2]*=np.exp(gammaln(n/2+1.5)-gammaln(1.5)-gammaln(n/2+2))
    return out
def check(t):
    from itertools import combinations
    n=8;l=np.eye(2)*13;q=np.array([.31,.41]);x=np.random.default_rng(7751).normal(size=(8,2))*1.6
    up=np.eye(n)[np.array(list(combinations(range(n),4)))].sum(1)
    y=np.eye(n)[np.array(list(combinations(range(n),3)))].sum(1)
    R=(y@up.T==3).astype(float);P=np.eye(len(up))-R.T@np.linalg.solve(R@R.T,R)
    def psi(x):
        d=x[:,None,:]-x[None,:,:];d-=np.rint(d@np.linalg.inv(l))@l
        f=np.maximum(0,1-(d*d).sum(2)[:,:,None]/np.array([2.15,3.04,4.1,5.5])**2)**3
        a=(x@q+((d@q)*(f@t[1:])).sum(1))/2
        return P@np.prod(np.where(up>0,np.cos(a),np.sin(a)),1)
    z=psi(x);S=z@z
    G=sum(np.linalg.norm(psi(x+h)-psi(x-h))**2/(.00002**2) for h in np.eye(2*n).reshape(-1,n,2)*.00001)
    a=evaluate(x.ravel(),l,q,t,True)
    diff=abs([S,G]-a[:2]);print('check',S,G,a,diff,flush=True)
    assert max(diff)<1.e-9 and max(abs(R@z))<1.e-10
    return dict(value=S,deriv=G,diff=diff,raiseError=max(abs(R@z)))
def test(key,t,training=False):
    r=load('magnon')[key];n=r['n'];q=np.array(r['q'])
    cell=8*fc.a if n==64 else fc.L
    if n==64:q=2*np.pi*np.linalg.inv(cell.T)[1]
    assert np.allclose(cell@q/(2*np.pi),[0,1])
    y=bank('race'+key);y=y[:len(y)//2] if training else y[len(y)//2:] if n==64 else y
    if training:y=y[:,::3]
    x=y[:,:,7:];K=5.e5/n/32**2
    o=evaluate(x,cell,q,t);a=evaluate(x[:,:2],cell,q,t,True)
    diff=abs(a-o[:,:2]).max((0,1))/abs(a).mean((0,1))
    assert (o[:,:,0]>0).all() and diff.max()<1.e-5,diff
    e=y[:,:,5];w=o[:,:,0];b=o[:,:,1];E=leave(w*e+K*b)/leave(w)
    m=dict(n=n,q=q,t=t,quad=diff,ess=w.mean()**2/(w*w).mean(),norm=err(leave(w)),parent=err(leave(e)),Sz=err(leave(K*o[:,:,2])),
           E=err(E),cost=err(E-leave(e)),kinetic=err(K*leave(b)/leave(w)),bare=K*n*(q@q)/4)
    print(key,m,flush=True);save('singlet'+key,m)
    np.save(cache/('s0'+key),o)
if __name__=='__main__':
    t=np.array(load('motionFM32')['t'])
    save('singletCheck',check(t))
    for key in sys.argv[1:]:test(key,t)
