import sys, time, json, numpy as np, pair
L=int(sys.argv[1]); seed=int(sys.argv[2]); fn=sys.argv[3]; grid=sys.argv[4]; burn=int(sys.argv[5]); count=int(sys.argv[6])
sc=json.load(open(sys.argv[7]))
c=pair.dirac(L,L); N=c.N
x=np.load(fn)
def hill(ee):
    med=np.median(ee); d=np.sort(np.abs(ee-med))[::-1]; kk=max(5,int(0.02*len(d)))
    return 1/np.mean(np.log(d[:kk]/d[kk])) if d[kk]>0 else np.nan
for g in grid.split(';'):
    kind,t,cc=g.split(',')
    t=float(t); cc=float(cc)
    if kind=='tanh': p=-cc*N
    elif kind=='lan': p=0.0
    else: p=2.0
    tw=np.array([t, sc['m'], sc['q'], p])
    t0=time.time()
    y,o,a,xs=c.run(x.copy(), tw, seed, burn, count, 2, 1, mode=1)
    e=o[...,3]/N
    m,s=pair.mean_se(e)
    print(f'L{L} seed{seed} {kind} t={t} c={cc} E/N {m:.6f} ({s:.6f}) acc {a.mean():.3f} hill {hill(e.ravel()):.2f} n {e.size} {time.time()-t0:.1f}s', flush=True)
    np.savez(f'b_L{L}_{kind}_t{t}_c{cc}_seed{seed}.npz', e=e, x=y, xs=xs, tw=tw)
