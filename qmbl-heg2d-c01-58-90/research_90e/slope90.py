import numpy as np, sys
from scipy.stats import spearmanr, linregress
d=sys.argv[1]; lp=np.load(d+'/samples.npz')['lp_s']; nb=len(lp)
print(d,'blocks',nb)
for b in range(max(0,nb-16),nb):
    l=lp[b]; print('block %3d mean %8.3f median %8.3f min %8.2f max %7.2f'%(b+1,l.mean(),np.median(l),l.min(),l.max()))
for lo,hi in [(nb-20,nb),(nb-10,nb),(nb-5,nb)]:
    x=np.arange(lo+1,hi+1)
    for nm,y in [('mean',lp.mean(1)),('median',np.median(lp,1)),('min',lp.min(1))]:
        r=linregress(x,y[lo:hi]); print('fit blocks %d-%d %s slope %.4f +- %.4f'%(lo+1,hi,nm,r.slope,r.stderr))
for lag in [5,10]:
    if nb>lag: print('Spearman chain order blocks %d vs %d: %.3f'%(nb-lag,nb,spearmanr(lp[nb-1-lag],lp[-1])[0]))
