# SPDX-License-Identifier: Apache-2.0
"""Differentiate the full-coordinate Rayleigh quotient in twelve charge triads."""
from prepare_flow import *
from move import I,J,G,w,L
cos_tensor=(G[:,:,None]*G[:,None,:]).reshape(-1,4)
from scipy.special import erfc
from ctypes import CDLL,c_void_p,c_int
from itertools import product
fn=CDLL(str((folder/'orbit.so').resolve())).eval_orbits
fn.argtypes=[c_int]*4+[c_void_p]*8
fn.restype=None
idx=np.flatnonzero(np.load('models.npz')['twelve'])
K,signs,abc,starts,sizes=select(idx)
K=np.ascontiguousarray(K)
assert len(K)<128 and np.all(signs>0) and abc.min()>=0
# rigorous uniform spectral norm bound for each Hessian
scale=0.5*np.sqrt(26.)*(K[abc[:,starts]]**2).sum((0,2))
def orbits(x,v,par=None):
    x=np.ascontiguousarray(x,dtype=float)
    v=np.ascontiguousarray(v,dtype=float)
    assert x.shape==(len(x),26,2) and v.shape==(len(x),52)
    n=12 if par is None else 1
    assert par is None or par.shape==(12,)
    coeff=np.repeat((np.ones(12) if par is None else par)/scale/sizes,sizes)
    ids=np.repeat(np.arange(12)%n,sizes)
    terms=np.ascontiguousarray(np.column_stack([abc.T,ids]),dtype=np.int32)
    g=np.zeros((len(x),n,52))
    H=np.zeros((len(x),n,52,52));D=np.zeros_like(H)
    fn(len(x),len(K),len(ids),n,*(a.ctypes.data for a in (K,terms,coeff,x,v,g,H,D)))
    return g,H,D
def gram(a,b):
    return a@b.transpose(0,2,1)
def coulomb(y,u):
    """Derivatives of V(y+u t) by pair separations, with the same Ewald cutoffs as move.py."""
    d = y[:,I]-y[:,J]
    d -= np.rint(d)
    du = u.reshape(-1,N,2,u.shape[-1])
    v = du[:,I]-du[:,J]
    phase = d@G.T
    grad = (-2*np.sin(phase)*w)@G
    hess = ((-2*np.cos(phase)*w)@cos_tensor).reshape(*d.shape,2)
    for m,n in product(range(-2,3),repeat=2):
        r = d+np.array([m,n])
        r2 = (r*r).sum(-1)
        a = 3.5
        b = 2*a/np.sqrt(np.pi)*np.exp(-a*a*r2)
        p = -(erfc(a*np.sqrt(r2))/np.sqrt(r2)+b)/r2
        h = (2*a*a*b-3*p)/r2
        grad += p[...,None]*r
        hess += h[...,None,None]*r[...,None]*r[...,None,:]
        hess[:,:,0,0] += p
        hess[:,:,1,1] += p
    lin = np.einsum("npi,npij->nj",grad,v)
    quad = np.einsum("npik,npij->nkj",v,hess@v)
    return lin/(N*L),quad/(N*L)


def derive(x,u,v):
    g,h,d=orbits(x,v)
    lin,quad=coulomb(x,g.transpose(0,2,1))
    tr=np.trace(h,axis1=2,axis2=3)
    dg=np.trace(d,axis1=2,axis2=3)
    hu=(h@u[:,None,:,None])[...,0]
    a,b=h.reshape(len(x),12,-1),d.reshape(len(x),12,-1)
    hd=gram(a,b)
    c1=lin-(2*(hu*u[:,None]).sum(2)+dg)/DEN
    c2=quad+(6*gram(hu,hu)+hd+hd.transpose(0,2,1))/DEN
    return tr,-gram(a,a),1e6*c1,1e6*c2
def calc(seed):
    z=dict(np.load(folder/f'prep{seed}.npz'))
    e=z['e']-z['e'].mean()
    a,b,c,d=map(np.concatenate,zip(*(derive(*(z[k][sl] for k in ['x','u','v'])) for sl in np.array_split(np.arange(len(e)),300))))
    a-=a.mean(0)
    f=c+e[:,None]*a
    cross=c[:,:,None]*a[:,None,:]
    h=d+cross+cross.transpose(0,2,1)+e[:,None,None]*(a[:,:,None]*a[:,None,:]+b)
    np.savez(folder/f'fit{seed}.npz',forces=f.reshape(24,400,12).mean(1),h=h.mean(0),cov=a.T@a/len(e))
    print(seed,f.mean(0).round(2),flush=True)
def finite(x,u,v,w,par):
    g,H,D=orbits(x,v,par)
    A=H[:,0]+np.eye(52)
    sign,log=np.linalg.slogdet(A)
    assert (sign>0).all()
    inv=np.linalg.inv(A)
    new=(inv@u[...,None])[...,0]
    dl=(inv*D[:,0]).sum((1,2))
    delta=((new-u)*(new+u)).sum(1)-dl
    c=delta/DEN+potential(x+g.reshape(x.shape))-w
    return np.column_stack([log,c*1e6])
def check():
    z=dict(np.load(folder/'prep642817.npz'))
    x,u,v,w=[z[k][:8] for k in ('x','u','v','w')]
    g,h,d=orbits(x,v)
    y,df=fields(x,v,select(idx),True)
    np.testing.assert_allclose(g,df.transpose(0,2,1)/scale[:,None],atol=1e-13)
    step=1e-7
    a,b=[orbits(x+t*v.reshape(x.shape),v) for t in (step,-step)]
    np.testing.assert_allclose((a[0]-b[0])/(2*step),(h@v[:,None,:,None])[...,0],atol=1e-8)
    np.testing.assert_allclose((a[1]-b[1])/(2*step),d,atol=1e-6)
    l,ll,c,cc=derive(x,u,v)
    rng=np.random.default_rng(340)
    for i in range(3):
        par=rng.normal(size=12)
        p=.003
        a,b=[finite(x,u,v,w,par*t) for t in (p,-p)]
        first=np.column_stack([l@par,c@par])
        second=np.column_stack([par@ll@par,par@cc@par])
        for r,t in [((a-b)/(2*p),first),((a+b)/(p*p),second)]:
            print('derivative errors',abs(r-t).max(0),flush=True)
            np.testing.assert_allclose(r,t,atol=1e-5,rtol=2e-5)
if __name__=='__main__':
    check()
    if 'run' in sys.argv:
        with ProcessPoolExecutor(4) as pool: list(pool.map(calc,fitseeds))
