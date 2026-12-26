"""Exact energies from the correlation functions written by `walk exact`, Ha per electron. Two estimates, whose errors have opposite signs:

decay   A mixture v of the trial states is chosen that decays slowest between two times. Its correlation function is a sum of falling exponentials with positive weights,
        N(t) = sum_j p_j exp(-(E0 + D_j) t), so -d ln N/dt is an upper bound at every t and falls to the exact energy E0. The mixture is chosen on five sixths of the
        data and measured on the rest, so that it can't follow the noise. The last step to E0 is a fit with D_j = 0 or above the lowest pair excitation of free electrons.
        Each of the 24 excited states may hold about 5% of the norm, less in proportion below the plasma frequency, where few states lie. The finite time step makes this
        estimate too low, because the walk moves a little slower than its clock.
mixed   H_v(t) / N_v0(t), the local energy of the plain trial state after the time t. It falls to E0 as E0 + sum_j b_j D_j exp(-D_j t). The time step hardly matters here,
        but the excited states die out more slowly than in the decay. Two fits take v = the plain state, whose b_j are positive, two take a mixture.

    python3 gas3d/walk_fit.py FILE...          one line for each run
    python3 gas3d/walk_fit.py -v FILE...       also the energies against imaginary time
    python3 gas3d/walk_fit.py --csv FILE...    the table runs/walk.csv, which limits.py reads
"""
import sys

import numpy as np
from scipy.optimize import nnls


def read(name):
    x = np.fromfile(name); up, down, rs, step, stride, lags, nf, e0 = x[:8]; lags, nf = int(lags), int(nf); n = int(up + down); row = nf * nf + nf
    b = x[10:]; b = b[:len(b) // (1 + (lags + 1) * row) * (1 + (lags + 1) * row)].reshape(-1, 1 + (lags + 1) * row); y = b[:, 1:].reshape(-1, lags + 1, row); C = y[..., :nf * nf].reshape(len(b), lags + 1, nf, nf)
    return dict(up=int(up), down=int(down), n=n, rs=rs, dt=step, step=step * stride, unit=1 / (n * rs * rs), zero=e0, C=C, H=y[..., -nf:])


def mixture(C, a, b, cut):
    """the combination of trial states with the slowest decay between lags a and b, without directions that are mostly noise"""
    A, B = (.5 * (C[k] + C[k].T) for k in (a, b)); w, U = np.linalg.eigh(A); keep = w > cut * w.max(); P = U[:, keep] / np.sqrt(w[keep])
    return P @ np.linalg.eigh(P.T @ B @ P)[1][:, -1]


def curves(D, a, b, cut, folds=6):
    """for every block: N_vv(t), N_v0(t) and H_v(t) of a mixture v chosen without the block; 0 is the plain state"""
    C, H = D['C'], D['H']; m = len(C); fold = np.arange(m) * folds // m; total = C.sum(0); ref = mixture(total, a, b, cut); out = []
    for g in range(folds):
        v = mixture(C[fold != g].sum(0), a, b, cut); v = v * np.sign(v @ total[0] @ ref) / np.sqrt(v @ total[0] @ v)
        out += [np.stack([np.einsum('a,tab,b->t', v, C[i], v), C[i][..., 0] @ v, H[i] @ v]) for i in np.flatnonzero(fold == g)]
    return np.array(out)


def jackknife(f, X):
    J = np.array([f(X.sum(0) - x) for x in X]); J = J - J.mean(0); return f(X.sum(0)), (len(X) - 1) / len(X) * J.T @ J


def extrapolate(D, X, first, spread=.05):
    """most likely E0 and its error"""
    N = X[:, 0]; t = np.arange(N.shape[1]) * D['step']; y, cov = jackknife(lambda n: n / n[first], N); keep = np.flatnonzero((np.arange(len(t)) > first) & (np.sqrt(np.diag(cov)) < .1 * y))
    if len(keep) < 3: return np.nan, np.nan, 0, 0                                          # too noisy
    c, V = y[keep], cov[np.ix_(keep, keep)]; sd = np.sqrt(np.diag(V)); w, U = np.linalg.eigh(V / np.outer(sd, sd)); ok = w > 1e-7 * w.max(); P = (U[:, ok] / np.sqrt(w[ok])).T / sd
    shell = [0, 1, 7, 19, 27, 33, 57]; gap = (2 * np.pi) ** 2 / (4 * np.pi / 3 * D['n']) ** (2 / 3); assert D['up'] in shell                # the next shell is always one unit of |n|^2 higher
    D_j = np.r_[0, np.geomspace(gap, 300, 24)]; own = -np.log(y[keep][1:] / y[keep][:-1]) / D['step']; soft = np.diag(np.r_[0, 1 / (spread * np.minimum(1, D_j[1:] / np.sqrt(3 * D['rs'])))])[1:]

    def chi2(e):
        B = np.exp(-np.outer(t, e + D_j)); A = np.vstack([P @ B[keep], 1e6 * B[first:first + 1], soft * np.exp(-(e + D_j) * t[first])])
        return nnls(A, np.r_[P @ c, 1e6, np.zeros(24)])[1] ** 2
    e = np.linspace(own.min() - 5, own.min() + 5, 200)
    for _ in range(3):                                        # closes in on the region of small chi2
        x = np.array([chi2(q) for q in e]); near = np.flatnonzero(x < x.min() + 15 * max(1, x.min() / max(1, ok.sum() - 3))); e_old, e = e, np.linspace(e[max(near[0] - 1, 0)], e[min(near[-1] + 1, 199)], 200)
    p = np.exp(-.5 * (x - x.min()) / max(1, x.min() / max(1, ok.sum() - 3))); p /= p.sum(); mean = p @ e_old
    return (D['zero'] + mean) * D['unit'], np.sqrt(p @ (e_old - mean) ** 2) * D['unit'], x.min(), ok.sum()


def extrapolate_mixed(D, X, start, positive, spread):
    """most likely limit of H_v(t) / N_v0(t) and its error, from the times after `start`"""
    t = np.arange(X.shape[2]) * D['step']; q, V = jackknife(lambda n: n[2] / n[1], X); sd = np.sqrt(np.diag(V)); keep = np.flatnonzero((t >= start) & (sd < 30 * sd[max(1, np.searchsorted(t, start))]))
    c, V = q[keep] - D['zero'], V[np.ix_(keep, keep)]; sd = np.sqrt(np.diag(V)); w, U = np.linalg.eigh(V / np.outer(sd, sd)); ok = w > 1e-6 * w.max(); P = (U[:, ok] / np.sqrt(w[ok])).T / sd
    D_j = np.geomspace((2 * np.pi) ** 2 / (4 * np.pi / 3 * D['n']) ** (2 / 3), 300, 24); T = np.exp(-np.outer(t[keep], D_j)); soft = np.diag(1 / (spread * np.minimum(1, D_j / np.sqrt(3 * D['rs']))))

    def chi2(e):                                              # (q - E0) (1 + sum_j b_j exp(-D_j t)) = sum_j b_j D_j exp(-D_j t)
        A = np.vstack([P @ ((D_j - (c - e)[:, None]) * T), soft]); y = np.r_[P @ (c - e), np.zeros(24)]
        return nnls(A, y)[1] ** 2 if positive else ((A @ np.linalg.lstsq(A, y, rcond=None)[0] - y) ** 2).sum()
    e = np.linspace(c.min() - 3, c.min() + 3, 300)
    for _ in range(3):
        x = np.array([chi2(q) for q in e]); near = np.flatnonzero(x < x.min() + 15); e_old, e = e, np.linspace(e[max(near[0] - 1, 0)], e[min(near[-1] + 1, 299)], 300)
    p = np.exp(-.5 * (x - x.min()) / max(1, x.min() / max(1, ok.sum() - 3))); p /= p.sum(); mean = p @ e_old
    return (D['zero'] + mean) * D['unit'], np.sqrt(p @ (e_old - mean) ** 2) * D['unit']


def summary(fits):
    """mean of several fits to the same data; its error holds their own error and their scatter"""
    e = np.array([f[0] for f in fits]); return np.nanmean(e), np.hypot(np.nanmean([f[1] for f in fits]), np.nanstd(e))


def energy(name, how=''):
    D = read(name); s = D['step']; w = np.sqrt(3 * D['rs']); out = []                        # w: plasma frequency
    plain = np.stack([D['C'][..., 0, 0], D['C'][..., 0, 0], D['H'][..., 0]], 1); late = [extrapolate_mixed(D, plain, start, True, .2) for start in (0, .4 / w)]
    for ta, tb, cut in ((.5, 1.5, 1e-3), (1., 2., 1e-3), (1., 2., 1e-2)):
        a, b = max(1, round(ta / w / s)), round(tb / w / s); X = curves(D, a, b, cut); out += [extrapolate(D, X, first) for first in (0, a)]
        if (ta, cut) != (1., 1e-3): late.append(extrapolate_mixed(D, X, .4 / w, False, .1))
    decay, mixed = summary(out), summary(late)
    if how == '--csv': print('HEG3D/sc_%d_P_%d_%d_%g,%.5f,%.8f,%.1e,%.8f,%.1e' % (D['n'], D['up'], D['down'], D['rs'], D['dt'], *decay, *mixed)); return D, decay, mixed
    show = lambda best, fits: '%.8f(%.0f)  [%s]' % (best[0], 1e8 * best[1], ' '.join('%.0f' % (1e8 * (f[0] - best[0])) for f in fits))
    print('%2d+%-2d rs %-4g step %.5f  decay %s  mixed %s' % (D['up'], D['down'], D['rs'], D['dt'], show(decay, out), show(mixed, late)))
    if how == '-v':
        own, V = jackknife(lambda q: D['zero'] - np.log(q[0][1:] / q[0][:-1]) / s, X); mixed, M = jackknife(lambda q: q[2] / q[1], X); n = X[:, 0].sum(0)
        for k in range(0, len(own), 2): print('    t %.3f  norm %.4f  upper bound %.8f(%.0f)  mixed %.8f(%.0f)' % (k * s, n[k] / n[0], own[k] * D['unit'], 1e8 * V[k, k] ** .5 * D['unit'], mixed[k] * D['unit'], 1e8 * M[k, k] ** .5 * D['unit']))
    return D, decay, mixed


if __name__ == '__main__':
    how = sys.argv[1] if sys.argv[1][0] == '-' else ''
    if how == '--csv': print('instance_id,step,decay,decay_sigma,mixed,mixed_sigma')
    for name in sys.argv[1 + bool(how):]: energy(name, how)
