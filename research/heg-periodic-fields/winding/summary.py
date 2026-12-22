"""Unweighted mean of two twists. Subtract within-chain before averaging correlated estimators."""
from double import *
def mean(xs):
    a,b=np.array(xs).T
    return np.array([a.mean(),np.linalg.norm(b)/len(b)])
def gap(a,b):return [a[0]-b[0],np.hypot(a[1],b[1])]
def compare():
    old=load('comparison');out={}
    for rs in ('30','31','32','33'):
        v=old[rs]['mean'];E,C,S=[mean([readout('jointLWCfm'+j)['rows'][rs][k] for j in '01']) for k in ['E','cost','spin']]
        out[rs]=dict(E=E,cost=C,spin=S,vsOldFluid=gap(v['trendLPM'],E),vsPolarizedFluid=gap(v['trendLFM'],E),
            vsSingletFluid=gap(v['windowLFM'],E),vsStripe=gap(v['stripe'],E))
        print(rs,np.round(list(out[rs].values()),5).T)
    for t in ['LFM','LWCfm']:
        z=[readout('contrast'+t+i) for i in '01']
        out[t]={k:mean([a[k] for a in z]) for k in z[0]}
        print(t,out[t])
    k='WCfm32';y=bank('race'+k)[8:]
    a,b=[np.load(cache/('weight'+k+'.npz'))[i][8:] for i in ['a','b']]
    e=a*y[:,:,4]+b
    def result(tag):
        w,t=np.load(cache/(tag+k+'.npz'))['val'].reshape(16,-1,4)[8:,:,:2].transpose(2,0,1)
        return leave(e*w+5.e5/64/32**2*a*t)/leave(a*w)
    out['holdout64']=dict(cost=err(result('joint')-leave(e)/leave(a)),saving=err(result('frozen')-result('joint')))
    print('held',out['holdout64'])
    store('summary',out)
if __name__=='__main__':compare()
