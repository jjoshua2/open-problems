import numpy as np
listed=-0.4287177
for s in (11,22):
    e=np.load(f'd1long_L20_t0.2_seed{s}.npz')['e']
    ee=e.ravel()
    print('seed',s,'n',ee.size,'mean',ee.mean())
    order=np.argsort(ee)
    print(' lowest', np.round(ee[order[:5]],5))
    print(' highest', np.round(ee[order[-5:]],5))
    # drop most extreme k
    for k in (1,2,4):
        idx=np.argsort(np.abs(ee-np.median(ee)))
        keep=idx[:-k]
        print('  drop',k,'extremes mean', ee[keep].mean())
    # winsorize
    lo,hi=np.quantile(ee,[0.01,0.99])
    print('  winsor 1%', np.clip(ee,lo,hi).mean())
