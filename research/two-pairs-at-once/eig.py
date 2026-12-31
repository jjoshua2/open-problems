import numpy as np, sys, scipy.linalg as sl
A = np.load(sys.argv[1]); n = int(A['n']); u = 1e6 / n; w, e, f, h = A['w'], A['e'], A['f'], A['h']
one = np.array([1.0, 1, 1, 0])
def mats(i): W = w[i] / w[i].sum(); return (f[i] * W[:, None]).T @ h[i], (f[i] * W[:, None]).T @ f[i]
def low(H, S, k):
    v, c = sl.eig(H[np.ix_(k, k)], S[np.ix_(k, k)]); d = np.zeros(4); ov = abs((c.T @ S[np.ix_(k, range(4))] @ one)) / np.sqrt(abs(np.einsum('ik,ij,jk->k', c.conj(), S[np.ix_(k, k)], c)))
    j = np.argmax(ov); d[k] = np.real(c[:, j]); return np.real(v[j]), d / d[0]
en = lambda H, S, d: d @ H @ d / (d @ S @ d)
N = len(w); al = np.arange(N); H, S = mats(al); print(N, 'samples, E', (w @ e / w.sum()) * u)
e0 = en(H, S, one)
for name, k in (('B, pm B, X B', [0, 1, 2]), ('with X2', [0, 1, 2, 3])):
    v, d = low(H, S, k); print(f'{name:14s} gain {(e0 - v) * u:7.1f}  coefficients', np.round(d, 3), end='  | half and half: ')
    for a, b in ((al[::2], al[1::2]), (al[1::2], al[::2])):
        d = low(*mats(a), k)[1]; Hb, Sb = mats(b); print(f'{(en(Hb, Sb, one) - en(Hb, Sb, d)) * u:.1f}', end=' ')
    print()
g = []
for a in np.array_split(np.random.default_rng(0).permutation(N), 16):
    i = np.setdiff1d(al, a); H1, S1 = mats(i); g.append(low(H1, S1, [0, 1, 2])[0] - low(H1, S1, [0, 1, 2, 3])[0])
g = np.array(g) * u; print('gain of X2 beyond the three: %.1f +- %.1f (jackknife)' % (np.mean(g), np.sqrt(15 * np.var(g))))
