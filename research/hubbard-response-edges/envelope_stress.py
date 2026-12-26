"""Post-hoc chain sensitivity checks. Do not substitute these for the fixed gate."""
from envelope_fresh import read
from envelope import Point,coefficients,estimator
from joint import kernel,local,contrast
from analyze import save
from bridge_stats import STRIPES,weights
import numpy as np

def check(n):
    a,b,j,m=read(n)
    w=np.ones(8) if n==16 else np.sqrt([1.,2.,1.])
    x,y=Point(a,w),Point(b,w)
    c=coefficients()
    def measure(s):
        return estimator(x,y,j,m,6*n,x.response(s,n,c),y.response(s,n,c),.5)
    k=kernel(a,b,j,m,n,STRIPES['eight' if n==16 else 'one'])
    pr=local(k,n,0.)*weights(a)
    raw=measure('raw');trial=measure('half');mixed=measure('mixed')
    boot=np.random.default_rng(90211+n).multinomial(40,np.full(40,.025),size=20000)
    ii,jj=np.triu_indices(40,1)
    omit=np.ones((len(ii),40));omit[np.arange(len(ii)),ii]=omit[np.arange(len(ii)),jj]=0
    def samples(v):
        a=v[...,:2].sum(0)
        def ratio(w):
            c=w@a
            return c[:,0]/c[:,1]
        return ratio(boot),ratio(omit)
    e0,e1=samples(trial)
    for label,z in [('PR_parent',pr),('raw',raw),('mixed',mixed)]:
        d,s,h=contrast((1,z),(-1,trial))
        drift,drift_se,_=contrast((1,z[40:]),(-1,z[:40]))
        change,change_se,_=contrast((1,z[40:]),(-1,z[:40]),(-1,trial[40:]),(1,trial[:40]))
        b0,b1=samples(z)
        lo,hi=np.quantile(b0-e0,[.025,.975])
        stats=dict(ly=n,comparator=label,gain=d,se=s,bootstrap_low=lo,bootstrap_high=hi,
                   least_gain_after_two_deletions=(b1-e1).min(),reference_drift=drift,
                   reference_drift_se=drift_se,gain_drift=change,gain_drift_se=change_se)
        print(n,label,'chain percentile interval, least after two deletions, late minus early comparator and gain (millionths)',
              np.round(1e6*np.array([lo,hi,(b1-e1).min(),drift,drift_se,change,change_se]),2))
        yield stats
if __name__=='__main__':save('envelope_stress.csv',[s for n in (16,32) for s in check(n)])
