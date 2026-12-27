import sys, time, json, numpy as np, pair, second
L=int(sys.argv[1]); seed=int(sys.argv[2]); grid=sys.argv[3]
sc=json.load(open(f'scan{L}.json'))
c=pair.dirac(L,L); nr=second.near(c,-1)
x=np.load(f'start{L}.npy')
count=int(sys.argv[4]) if len(sys.argv)>4 else 40
for g in grid.split(';'):
    t,s=map(float,g.split(','))
    t0=time.time()
    tw=[t, sc['m'], sc['q'], s, sc['w'], 0.25, 0.0, sc['k']]
    y,o,a,xs=second.run2(c,nr,x.copy(),tw,seed,30,count,2,1)
    e=o[...,4]/c.N
    m,se=pair.mean_se(e)
    ee=e.ravel(); med=np.median(ee); d=np.sort(np.abs(ee-med))[::-1]
    kk=max(5,int(0.02*len(d)))
    hill=1/np.mean(np.log(d[:kk]/d[kk])) if d[kk]>0 else np.nan
    print(f'L{L} t={t} s={s} E/N {m:.6f} ({se:.6f}) acc {a.mean():.3f} hill {hill:.2f} n {ee.size} nan {np.isnan(ee).sum()} {time.time()-t0:.1f}s', flush=True)
    np.savez(f'd2_L{L}_t{t}_s{s}_seed{seed}.npz', e=e, x=y)
