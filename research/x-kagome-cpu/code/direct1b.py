import sys, time, json, numpy as np, pair
L=int(sys.argv[1]); ts=[float(t) for t in sys.argv[2].split(',')]; seed=int(sys.argv[3]); fn=sys.argv[4]
sc=json.load(open(f'scan{L}.json'))
c=pair.dirac(L,L)
x=np.load(fn)
for t in ts:
    t0=time.time()
    tw=pair.factor(t, sc['m'], sc['q'])
    y,o,a,xs=c.run(x.copy(), tw, seed, 15, 20, 2, 1, mode=1)
    e=o[...,3]/c.N
    m,s=pair.mean_se(e)
    ee=e.ravel(); med=np.median(ee); d=np.sort(np.abs(ee-med))[::-1]
    kk=max(5,int(0.02*len(d)))
    hill=1/np.mean(np.log(d[:kk]/d[kk])) if d[kk]>0 else np.nan
    print(f'L{L} seed{seed} t={t} E/N {m:.6f} ({s:.6f}) acc {a.mean():.3f} hill {hill:.2f} n {ee.size} {time.time()-t0:.1f}s', flush=True)
    np.savez(f'd1_L{L}_t{t}_seed{seed}.npz', e=e, x=y)
