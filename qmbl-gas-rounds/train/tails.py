import sys
from pull import *
s, inst, p = load(sys.argv[1]); E = Engine(inst, p); n, rs, D = E.n, E.rs, E.dim
x, tau = s['x'], float(s['tau']); X, e = [], []
for i in range(int(sys.argv[2])):
    x, _, _ = E.sample(p, x, tau, 12, 77 + i); X.append(x), e.append(E.energy(p, x)[0] / n * 1e6)
X, e = np.concatenate(X), np.concatenate(e); r = X.reshape(len(X), n, D) / rs
o = star(p, D); z = np.where(np.arange(n)[:, None] < E.nup, 1., o[:, -1])
Q = (abs((z * np.exp(1j * r @ o[:, :-1].T)).sum(1)) ** 2 / n**2).mean(1)
print('E %.2f +- %.2f sd %.1f median %.1f' % (e.mean(), e.std() / len(e)**.5, e.std(), np.median(e)))
for lo, hi in ((0, .02), (.02, .04), (.04, .06), (.06, .08), (.08, .1), (.1, .13), (.13, .16), (.16, 1)):
    k = (Q >= lo) & (Q < hi)
    if k.sum(): print('Q %.2f-%.2f: %5d samples, E %.1f +- %.1f, sd %.1f' % (lo, hi, k.sum(), e[k].mean(), e[k].std() / k.sum()**.5, e[k].std()))
# closest pair
rm = np.array([np.sqrt(np.partition(E.cell.nearest(y[:, None] - y[None], np)[1][np.triu_indices(n, 1)], 0)[0]) for y in r])
for q in (0, 5, 25, 50, 75, 95): pass
b = np.quantile(rm, [0, .01, .05, .25, .5, .75, 1])
for lo, hi in zip(b[:-1], b[1:]):
    k = (rm >= lo) & (rm <= hi); print('closest pair %.2f-%.2f: %5d samples, E %.1f +- %.1f, sd %.1f' % (lo, hi, k.sum(), e[k].mean(), e[k].std() / k.sum()**.5, e[k].std()))
print('quantiles of E', np.round(np.quantile(e, [0, .001, .01, .1, .5, .9, .99, .999, 1]), 0))
# sites: double occupied
G = 2 * np.pi * np.linalg.inv(p['lattice']).T
if n - E.nup == 0:
    a = np.angle(np.exp(1j * r @ G.T).sum(1)) / (2 * np.pi) @ p['lattice']; site = p['site'][0]
    d2 = np.stack([E.cell.nearest((r[:, :, None] - a[:, None, None] - site)[:, :, j], np)[1] for j in range(len(site))], 2)
    own = d2.argmin(2); twice = np.array([(np.bincount(q, minlength=len(site)) > 1).sum() for q in own])
    for k in np.unique(twice): print(k, 'sites taken twice:', (twice == k).sum(), 'samples, E %.1f' % e[twice == k].mean())
    print('mean square distance to the nearest site %.3f rs^2' % d2.min(2).mean())
