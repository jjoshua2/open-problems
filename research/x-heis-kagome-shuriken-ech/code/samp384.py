"""Direct sampling of shuriken 384 pair state times a factor. usage: samp384.py seed kind t [chains] [burn] [count] [thin]
kind: host | lan (F = 1 - t u) | sw (switched factor, stored q)"""
import sys, time, json, resource, numpy as np
sys.path.insert(0, '/workspace/x_heis_kse/work/research/x-heis-kagome-shuriken-ech/prior/second')
import pair, hosts
seed = int(sys.argv[1]); kind = sys.argv[2]; t = float(sys.argv[3])
C = int(sys.argv[4]) if len(sys.argv) > 4 else 16
burn = int(sys.argv[5]) if len(sys.argv) > 5 else 200
count = int(sys.argv[6]) if len(sys.argv) > 6 else 20
thin = int(sys.argv[7]) if len(sys.argv) > 7 else 2
c, x0, _ = hosts.load('/workspace/x_heis_kse/work/research/x-heis-kagome-shuriken-ech/prior/data/shuriken_8x8_from216.npz')
N = c.N
m = -167.6493149244315; q = 147.15132093476473
if kind == 'host': tw = pair.HOST; mode = 0
elif kind == 'lan': tw = np.array([t, m, 1e-8, 2.]); mode = 1
else: tw = np.array([t, m, q, 2.]); mode = 1
h = C // 2
x = np.concatenate([np.concatenate([x0] * (h // len(x0) + 1))[:h], c.start(C - h, seed)])
t0 = time.time()
# equilibrate with the sampled state itself
x, _, _, _ = c.run(x, tw, 500 + seed, 50, 1, 1, 0, mode)
x, o, a, xs = c.run(x, tw, seed, burn, count, thin, 1, mode)
col = 0 if kind == 'host' else 3
e = o[..., col] / N
mn, se = pair.mean_se(e)
ee = e.ravel(); med = np.median(ee); d = np.sort(np.abs(ee - med))[::-1]
kk = max(5, int(round(np.sqrt(len(d)))))
hill = 1 / np.mean(np.log(d[:kk] / d[kk]))
kk2 = max(5, int(0.02 * len(d)))
hill2 = 1 / np.mean(np.log(d[:kk2] / d[kk2]))
print(f'seed {seed} {kind} t={t} E/N {mn:.6f} ({se:.6f}) acc {a.mean():.3f} hill_sqrt {hill:.2f} hill2pct {hill2:.2f} n {ee.size} chains {C} stored/random {e[:h].mean():.6f}/{e[h:].mean():.6f} halves {e[:, :count//2].mean():.6f}/{e[:, count//2:].mean():.6f} {time.time()-t0:.0f}s peakMB {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024:.0f}', flush=True)
print('chain means', np.round(e.mean(1), 6), flush=True)
np.savez(f'/workspace/x_heis_kse/runs/s384_{kind}_t{t}_seed{seed}_n{ee.size}.npz', e=e, x=x, xs=xs, tw=tw, acc=a)
