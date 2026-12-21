from rings import cache,load
from features import feat,old,narrow
import numpy as np,ctypes as ct,sys,json
from pathlib import Path
out=Path('stiffness/data')
lib=ct.CDLL('./stiffness/fields_native.so')
lib.fields.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*3
lib.fields.restype=None
shells=np.array([1,2,4,5,8,9,10,13,16,17,18,20])
grid=np.mgrid[-11:12,-11:12].reshape(2,-1).T
norm=(grid*grid).sum(-1)
mult=np.bincount(norm)[:122]/2;mult[0]=0
ix=np.flatnonzero(mult)
coef=np.r_[np.ones(5),mult[shells],mult[shells[:3]]]
def fields(x):
    x=np.ascontiguousarray(x,dtype=float)
    n=x.shape[1]//2;assert n<=116
    y=np.empty((len(x),20,2*n+1));s=np.empty((len(x),122,2))
    lib.fields(n,len(x),x.ctypes.data,y.ctypes.data,s.ctypes.data)
    return y/coef[None,:,None],s[:,ix]/mult[None,ix,None]
def bank(tag):
    x=load(tag);n=x.shape[2]//2
    if tag.startswith(('bare','rep')):r=int(tag.split('_')[1])
    else:r=20 if tag.endswith('_20') else 30
    if tag=='fresh26':
        e=np.load(cache/'fresh26.npz')['e'].reshape(*x.shape[:2])
    else:e=np.load(cache/(tag+'.npy'))[:,:,5]
    u=None if tag=='fresh26' or tag.startswith(('bare','rep')) else np.load(cache/('U'+tag+'.npy'))
    return x.reshape(e.size,-1),n,r,e,u
def free(n):
    p=grid[norm.argsort()[:n//2]]
    assert (norm<=np.max((p*p).sum(1))).sum()==n//2
    return np.array([np.mean([1-np.isin((p+g)@[100,1],p@[100,1]).mean() for g in grid[norm==q]]) for q in ix])
def prepare(tag):
    x,n,r,e,u=bank(tag)
    K=5e5/n/r**2
    ref=fields(x[:1])[0][0];h=1.e-5;dx=h*np.eye(2*n)
    err=float(np.max(abs((fields(x[0]+dx)[0][:,:,0]-fields(x[0]-dx)[0][:,:,0]).T/(2*h)-ref[:,1:])))
    assert err<1.e-5,err
    k=2*np.pi/np.sqrt(n*np.pi)
    z=x[:32].reshape(-1,n,2)[:,:,0];wave=np.exp(1j*k*z)
    R=(wave*np.where(np.arange(n)<n//2,1,-1)).sum(1)
    exact=2*k*k*(abs(R)**2/n-((wave**2).sum(1)*R.conj()**2).real/n**2)
    deriv=(-2*k/n*(wave*R.conj()[:,None]).imag)**2
    identity=np.max(abs(deriv.sum(1)-exact))
    assert identity<1.e-10
    F=[];A=[];Q=[];S=[];C=[]
    for i in range(0,len(x),128):
        v=x[i:i+128]
        a,s=fields(v)
        g=a[:,:,1:];F.append(a[:,:,0].copy());S.append(s)
        Q.append(g@g.transpose(0,2,1));C.append(np.zeros((len(v),20)) if u is None else K*(g@u[i:i+len(v),:,None])[:,:,0])
    f=np.vstack(F);s=np.vstack(S)
    np.testing.assert_allclose(f[:,5:17],s[:,np.searchsorted(ix,shells),0],atol=1e-10)
    np.savez(cache/('metric'+tag),f=f,q=np.vstack(Q),c=np.vstack(C),e=e,n=n,r=r,err=err,identity=identity,
        spectrum=s.reshape(len(e),e.shape[1],len(ix),2).mean(1))
    print(tag,n,r,err,flush=True)
if __name__=='__main__':
    for t in sys.argv[1:]:prepare(t)
