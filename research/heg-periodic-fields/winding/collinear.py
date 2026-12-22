"""Closed collinear limit and near-collinear crossover in the diagonal angular metric."""
from jointlock import *
import bccspin as bb
from scipy.special import i0e,i1e
def diag(theta):
    n=theta.shape[-1];g=deep.angular(n,True)
    if n>128 and len(theta)>1:return np.concatenate([diag(t[None]) for t in theta])
    z=g[:,0,None]+1j*(np.sin(theta)[:,None]*g[:,1,None]+np.cos(theta)[:,None]*g[:,2,None])
    w=z.prod(2)*g[:,3]
    t=np.mean(z.conj()/z,axis=2)
    mean=w.sum(1).real
    return np.c_[mean*np.exp(gammaln(n/2+1.5)-gammaln(1.5)-gammaln(n/2+2)),(w*t).sum(1).real/mean]
def exact(n):
    k=np.array([0.,.25,.5,1.,2.,4.])
    delta=np.arcsin(np.sqrt(4*k/n))
    a=delta[:,None]*np.array([1,1,-1,-1])+np.pi*np.array([0,1,0,1])
    v=diag(np.tile(a,(1,n//4)));v[:,0]*=(1+n/2)
    assert np.max(abs(v[0]-[1,0]))<1.e-9
    return v
def check(k):
    if k=='bcc54':
        x=bank(k)[:,::93,7:].reshape(-1,162);h=readout('fitbcc')['history'][-1]
        a,g,b,d=bb.model(x,h['t']);theta=3*(a+h['lam']*b)
    else:
        t=np.array(readout('train1')['p']);q=np.pi*np.linalg.inv(fc.a.T)[0]
        if k=='hexWCfm0':
            from three import L
            q=np.array([1.,-1.])@np.linalg.inv(fc.a.T)*2*np.pi/3
            x=bank(k)[:,::44,7:].reshape(-1,216)
        else:
            n,L,_=geom(k);x=bank('race'+k)[:,::44,7:].reshape(-1,256)
        theta=one(x,L,q,t)[0]
    n=theta.shape[1];order=abs(np.exp(2j*theta).mean(1))
    b=n*(1-order)/8
    pred=i1e(b)/i0e(b)
    angle=.5*np.angle(np.exp(2j*theta).mean(1))
    proj=np.cos(theta-angle[:,None])
    # Conditional probability of M=0 using a single axis. The numerator flips spin i.
    phi=(np.arange(n+1)+.125)*np.pi/(n+1)
    z=np.cos(phi)[None,:,None]+1j*np.sin(phi)[None,:,None]*proj[:,None]
    w=z.prod(2)
    axis=(w*(z.conj()/z).mean(2)).sum(1).real/w.sum(1).real
    actual=np.concatenate([diag(theta[i:i+8]) for i in range(0,len(theta),8)])[:,1]
    return dict(m=len(theta),second=order.mean(),actual=actual.mean(),pred=pred.mean(),axis=axis.mean(),axisMae=abs(actual-axis).mean(),axisRmse=np.mean((actual-axis)**2)**.5,mae=abs(actual-pred).mean(),rmse=np.sqrt(np.mean((actual-pred)**2)))
if __name__=='__main__':
    k=np.array([0.,.25,.5,1.,2.,4.])
    theory=np.c_[i0e(k),i1e(k)/i0e(k)]
    res={n:exact(n) for n in [32,64,128,256,512]}
    checks={}
    for n,v in res.items():print(n,abs(theory-v).max(0),flush=True)
    for tag in ['bcc54','LWCfm0','LWCfm1','hexWCfm0']:
        checks[tag]=check(tag);print(tag,checks[tag],flush=True)
    store('collinear',dict(k=k,asymptote=theory,finite=res,checks=checks))
