"""Blind probes of 128-electron configurations. No assumption about spin or permission to change nodes."""
from jointlock import *
def evaluate(k):
    n,L,q=geom('LWCfm0');t=getlock()[:-5]
    y=bank(k);x=y[:,::max(1,y.shape[1]//24),7:];m=x.shape[:2];x=x.reshape(-1,256)
    reciprocal=np.array([[1,0],[0,1],[1,1]])@np.linalg.inv(fc.a.T)*(2*np.pi)
    def power(z):return (abs(np.exp(1j*z.reshape(-1,n,2)@reciprocal.T).mean(1))**2).mean(1)
    def stats(x):
        _,g=basis(x,L,q,t,(1,));g=g.reshape(len(x),2,-1)
        a=(g@g.transpose(0,2,1))/(n*q.dot(q))
        Y=np.stack([angles(x,L,v,t)[0] for v in np.eye(2)],2)
        return np.c_[power(x),power(Y),a[:,0,0],2*a[:,0,1]-a[:,1,1],a[:,0,1],a[:,1,1]]
    v=np.concatenate([stats(x[i:i+12]) for i in range(0,len(x),12)]).reshape(*m,6)
    # Every chain receives equal weight. Keep diagnostics for possible start-type dependence.
    z=np.array([leave(a) for a in v.transpose(2,0,1)])
    return np.r_[z[:4],[-z[4]/z[5]]]
if __name__=='__main__':
    res={}
    for tag in ['raceLWCfm','raceLstripe','raceLFM','raceLPM','dens128_30_','dens128_31_','dens128_32_','dens128_33_','sw128_']:
        a,b=[evaluate(tag+str(j)) for j in (0,1)]
        f=lambda z:np.array([err(k) for k in z])
        m=f(a)+f(b);m[:,1]=np.hypot(f(a)[:,1],f(b)[:,1])
        res[tag]=dict(mean=m/2,byTwist=[f(a),f(b)])
        print(tag,np.round(m[:,0]/2,6),np.round(m[:,1]/2,6),flush=True)
    store('positions',dict(names=['raw','transported','local','saving','optimal'],rows=res))
