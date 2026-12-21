"""Check the kinetic estimator after analytically integrating out both smooth factors."""
from compare import *
def check(key):
    tag='softbare74_30';m=Trial(tag,30);probe(m)
    p=np.array(result('alt'+tag)[-1]['params'])
    base=p.copy()
    base[m.base-23:m.base]=np.r_[np.zeros(21),1.,1.]
    base[m.base:]=0.
    y=bank(key);h=y.shape[:2]
    X=y[:,:,7:].reshape(-1,2*m.n);val=[]
    for i in range(0,len(X),512):
        z=X[i:i+512];a=m.ev(base,z);b=m.ev(p,z)
        kin=lambda u:-m.K*(u[:,1]+(u[:,3:]**2).sum(1))
        val.append(kin(a)+m.K*((b[:,3:]-a[:,3:])**2).sum(1)-kin(b))
    v=np.concatenate(val).reshape(h)
    a=dict(diff=stat(v),integrated=stat(y[:,:,5]+v),direct=stat(y[:,:,5]),balance=stat(y[:,:,2]-y[:,:,3]))
    print(key,a,flush=True);dump('balance'+key,a)
if __name__=='__main__':
    for k in ('repeatsoftbare74_30','alt2softbare74_30'):check(k)
