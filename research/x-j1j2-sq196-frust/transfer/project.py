"""Estimate H and residual on pilot draws, for training only."""
import numpy as np,sys,json
from scipy.linalg import eigh

def project(path):
    z=np.load(path)
    q=z['o']
    info=json.loads(str(z['info']))
    st=np.load(info['state'])
    t,m,_,s,w=st['tw'][:5]
    n=st['f'].shape[0]
    u=q[...,0]-m
    v=q[...,5]
    f=q[...,3,None]
    x=np.stack([np.ones_like(u),-t*u,s*v],axis=-1)/f
    y=np.stack([u,-t*(v+w),s*(z['basis']-m*v)],axis=-1)/f
    p=np.array([1.,info['scale'],info['quadratic']])
    np.testing.assert_allclose(x@p,1,atol=1.e-9)
    np.testing.assert_allclose(y@p,q[...,4]-m,atol=1.e-6)
    X,Y=x.reshape(-1,3),y.reshape(-1,3)
    H,S,V=X.T@Y,X.T@X,Y.T@Y
    H=(H+H.T)/2
    e0=eigh(H,S)[0][0]
    residual=V-2*e0*H+e0**2*S
    for lam in (None,0.,.04,.1,.2,.4):
        if lam is not None:
            p=eigh(H+lam*residual,S)[1][:,0]
            p/=p[0]
        a=x@p
        b=y@p
        e=(a*b).sum()/(a*a).sum()
        se=(a*b-e*a**2).mean(1).std(ddof=1)/np.sqrt(len(x))/(a*a).mean()
        yield [lam,*p[1:],(e+m)/n,se/n,((b-e*a)**2).sum()/n/(a*a).sum(),np.sum(a**2)**2/np.sum(a**4)/a.size]

if __name__=='__main__':
    print(json.dumps({k:list(project(k)) for k in sys.argv[1:]},indent=1))
