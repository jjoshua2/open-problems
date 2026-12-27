import sys, time, json, numpy as np, pair
L=int(sys.argv[1]); seed=int(sys.argv[2]); fn=sys.argv[3]; kind=sys.argv[4]; t=float(sys.argv[5]); burn=int(sys.argv[6]); count=int(sys.argv[7]); sc=json.load(open(sys.argv[8]))
c=pair.dirac(L,L); N=c.N
x=np.load(fn)
p = 0.0 if kind=='lan' else 2.0
tw=np.array([t, sc['m'], sc['q'], p])
t0=time.time()
y,o,a,xs=c.run(x.copy(), tw, seed, burn, count, 2, 1, mode=1)
e=o[...,3]/N
m,s=pair.mean_se(e)
ee=e.ravel(); med=np.median(ee); d=np.sort(np.abs(ee-med))[::-1]
kk=max(5,int(0.02*len(d)))
hill=1/np.mean(np.log(d[:kk]/d[kk]))
cm=e.mean(1)
print(f'L{L} seed{seed} {kind} t={t} E/N {m:.6f} ({s:.6f}) acc {a.mean():.3f} hill {hill:.2f} n {ee.size} {time.time()-t0:.1f}s', flush=True)
print('chain means', np.round(cm,6), flush=True)
np.savez(f'long_L{L}_{kind}_t{t}_seed{seed}.npz', e=e, x=y, xs=xs, tw=tw)
