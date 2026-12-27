import sys, time, json, numpy as np, pair
L=int(sys.argv[1]); seed=int(sys.argv[2]); fn=sys.argv[3]; ts=[float(v) for v in sys.argv[4].split(',')]; burn=int(sys.argv[5]); count=int(sys.argv[6]); sc=json.load(open(sys.argv[7]))
c=pair.dirac(L,L); N=c.N
x=np.load(fn)
def hill(ee):
    med=np.median(ee); d=np.sort(np.abs(ee-med))[::-1]; kk=max(5,int(0.02*len(d)))
    return 1/np.mean(np.log(d[:kk]/d[kk])) if d[kk]>0 else np.nan
for t in ts:
    tw=np.array([t, sc['m'], sc['q'], 0.0])
    t0=time.time()
    y,o,a,xs=c.run(x.copy(), tw, seed, burn, count, 2, 1, mode=1)
    e=o[...,3]/N
    m,s=pair.mean_se(e)
    print(f'L{L} seed{seed} lan t={t} E/N {m:.6f} ({s:.6f}) acc {a.mean():.3f} hill {hill(e.ravel()):.2f} n {e.size} {time.time()-t0:.1f}s', flush=True)
    print('  chain means', np.round(e.mean(1),6), flush=True)
    np.savez(f'scan_L{L}_lan_t{t}_seed{seed}.npz', e=e, x=y, xs=xs, tw=tw)
