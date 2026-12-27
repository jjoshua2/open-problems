import sys, time, json, numpy as np, pair, second
L=int(sys.argv[1]); seed=int(sys.argv[2]); grid=sys.argv[3]; fn=sys.argv[4]; sc=json.load(open(sys.argv[5]))
c=pair.dirac(L,L); nr=second.near(c,-1)
x=np.load(fn)
burn=int(sys.argv[6]); count=int(sys.argv[7])
def hill(ee):
    med=np.median(ee); d=np.sort(np.abs(ee-med))[::-1]; kk=max(5,int(0.02*len(d)))
    return 1/np.mean(np.log(d[:kk]/d[kk])) if d[kk]>0 else np.nan
for g in grid.split(';'):
    t,s=map(float,g.split(','))
    t0=time.time()
    tw=[t, sc['m'], sc['q'], s, sc.get('w',0.0), 0.25, 0.0, sc.get('k',1e9)]
    y,o,acc,xs=second.run2(c,nr,x.copy(),tw,seed,burn,count,2,1)
    e=o[...,4]/c.N
    m,se=pair.mean_se(e)
    ee=e.ravel()
    print(f'L{L} seed{seed} second t={t} s={s} E/N {m:.6f} ({se:.6f}) acc {acc.mean():.3f} hill {hill(ee):.2f} n {ee.size} nan {np.isnan(ee).sum()} {time.time()-t0:.1f}s', flush=True)
    print('  chain means', np.round(e.mean(1),6), flush=True)
    np.savez(f'd2_L{L}_t{t}_s{s}_seed{seed}.npz', e=e, x=y)
