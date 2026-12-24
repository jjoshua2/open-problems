import numpy as np, glob
for tag in ('star','pr52'):
    fs=sorted(glob.glob(f'blocks_{tag}/block_*.npz'))
    e=np.concatenate([np.load(f)['eloc'] for f in fs],1)
    lp=np.concatenate([np.load(f)['logpsi'] for f in fs],1)
    h=e.shape[1]//2
    for nm,sl in (('first half',slice(0,h)),('second half',slice(h,None))):
        u=e[0::2,sl].mean(1); c=e[1::2,sl].mean(1)
        print(tag,nm,'uniform %.1f+-%.1f compressed %.1f+-%.1f diff %.1f+-%.1f'%(u.mean(),u.std(ddof=1)/np.sqrt(len(u)),c.mean(),c.std(ddof=1)/np.sqrt(len(c)),u.mean()-c.mean(),np.hypot(u.std(ddof=1)/np.sqrt(len(u)),c.std(ddof=1)/np.sqrt(len(c)))))
    print(tag,'chain E',[round(v,1) for v in e.mean(1)])
    print(tag,'chain E sd', round(e.mean(1).std(ddof=1),1), 'chain log sd', round(lp.mean(1).std(ddof=1),2))
    # autocorrelation estimate of chain mean: compare se from chains vs naive
    print(tag,'quantiles E', np.round(np.quantile(e,[0.001,0.01,0.5,0.99,0.999]),0))
