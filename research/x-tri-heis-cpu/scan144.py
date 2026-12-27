import sys, time, numpy as np, pair, second, dirac_build as D
sys.path.insert(0, '..')
name = sys.argv[1]; ax=int(sys.argv[2]); ay=int(sys.argv[3]); seed=int(sys.argv[4]); n=int(sys.argv[5]); C=int(sys.argv[6]) if len(sys.argv)>6 else 32
inst, kind, size, cl = D.load(name)
N = len(cl['coords'])
h = D.dirac_hopping(cl, kind, size, ax, ay)
f, gap, e = D.projector_f(h)
bonds = [(i,j) for i,j,_ in cl['nn']]
c = pair.Cell(N, bonds, 1.0, np.ascontiguousarray(f))
t0=time.time()
x = c.start(C, seed)
x, o, a, xs = c.run(x, pair.HOST, seed, 60, 30, 2, 0, mode=0)
m, se = pair.mean_se(o[..., 0])
q = 1.5 * float(np.median(o[..., 1]))
nr = second.near(c, -1)
T = second.table2(c, nr, xs[:, -1])[:, -1]
w = float(np.median(T[:, 2])); k = 4 * float(np.median(np.abs(T[:, 2] - w)))
print(name, 'host %.6f(%.6f) gap %.4f q %.3f w %.3f k %.3f %.0fs' % (m/N, se/N, gap, q, w, k, time.time()-t0), flush=True)
tw = [0.3, m, q, 0.02, w, .25, .5, k]
x, o, a, xs = second.run2(c, nr, x, tw, seed+1, 20, n, 2, 0)
X = xs.reshape(-1, N)
T = second.table2(c, nr, X)
np.savez(f'{name}_s{seed}_T.npz', T=T, X=X, tw=tw, f=f)
print('sampled', len(X), 'acc', a.mean(), time.time()-t0, flush=True)
r = second.tune(c, T, X, tw, C, it=0); print('as sampled %.6f(%.6f)' % r[1:3])
one = [.25, m, np.log(q), 0., np.log(k)]; print('first order', second.tune(c, T, X, tw, C, start=one, free=(0,)))
for fr in ((0, 3), (0, 1, 2, 3, 4)):
    r = second.tune(c, T, X, tw, C, free=fr); print('second', fr, np.round(r[0], 5), '%.6f(%.6f) eff %.3f' % r[1:], flush=True)
np.savez(f'{name}_s{seed}_x.npz', x=x, tw=np.array(r[0], float), f=f, name=name)
