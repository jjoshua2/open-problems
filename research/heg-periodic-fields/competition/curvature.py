"""Compare actual finite-grid weights with continuum annuli. Use correlated residuals."""
import pool
from compete import save
import numpy as np
def main():
    (a,_),(b,_)=map(pool.pool,[0,1]);q=pool.basis(128)[2]
    n=np.array([((q>=k)&(q<k+1)).sum() for k in range(3)])
    t=(a+b)/2
    t=np.concatenate([t,t[:,:,1:4]@(n/n.sum())[:,None],t[:,:,1:4]@np.array([[1],[3],[5]])/9],axis=2)
    slope=t[:,3]-t[:,0];mid=(t[:,1]+t[:,2]-t[:,0]-t[:,3])/2
    def residual(power):
        r=np.arange(30.,34.)**power
        m=(r[1]+r[2]-r[0]-r[3])/(2*(r[3]-r[0]))
        return dict(ratio=m,resid=pool.est(mid-m*slope))
    # The simple power-law ansatz has a free additive constant and slope fitted to endpoints.
    ret=dict(n=n,slope=pool.est(slope),middle=pool.est(mid),sqrt=residual(.5),inverse=residual(-.5),
             order=['spin min','spin low','spin mid','spin high','spin tri','charge min','charge low','charge mid','charge high','charge tri','ReLow','ImLow','ReHigh','ImHigh','scaled variance','disjoint','grid','annulus'])
    save('curvature',ret)
    for j in [0,1,2,3,6,16,17]:print(n,j,*[np.round(a[j],8) for a in [ret['slope'],ret['middle'],ret['sqrt' if j!=6 else 'inverse']['resid']]])
if __name__=='__main__':main()
