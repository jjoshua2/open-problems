"""What would the own-energy factor add to a state? Forecast from samples of the plain state, for any state with a fast local energy.

psi = e^U D with zeros in D. psi' = f psi, f = exp(-T u / (1 + (u/w)^2)), and u is the local energy, less a constant m, a short drift away from the sample:
    u(x) = E(y) - (1 - a(y)) z(y) - m,    y = x + t [grad U + a grad log|D|](x),    a = 1 / (1 + q/c),    q = rs^2 (sum_i |grad_i log|D||^4)^(1/2)
z is the part of the local energy that diverges at the zeros. This is the form of X-own-energy-cells (research/fixed-node-26/METHOD.md of
branch claude/project-thread-g5l0gb), with t = T0/2 and c = 15 x the median of q.
Integrating by parts, E' = <f^2 (E + |grad ln f|^2 / 2)> / <f^2>, so no fourth derivatives are needed. This is linear in |grad u|^2, and the square of
the derivative along one random direction has just that mean. So one setting of t costs three more local energies per sample, plus two for all.

own.py run PARAMS.npz "NUP NDN RS" START.npz SEED OUT.npz ROUNDS "T1 T2 ..." [WALKERS STEP GAP]
own.py fit OUT.npz                T, w and m fitted on half of the walkers and the gain read on the other half, both ways"""
import sys
import time

import numpy as np
from scipy.optimize import minimize

from ibf import State
from move import move, walkers


def run(path, cell, start, seed, out, rounds, ts, W=512, tau=.5, gap=8):
    c = cell.split()
    S = State(path, int(c[0]), int(c[1]), float(c[2]))
    n, rng, t0, h, ts = S.n, np.random.default_rng(int(seed)), time.time(), 2e-2, [float(t) for t in ts.split()]
    W, tau, gap = int(W), float(tau), int(gap)
    q = lambda gd: S.rs ** 2 * np.sqrt(((gd.reshape(len(gd), n, 2) ** 2).sum(2) ** 2).sum(1))
    x = walkers(start, W, rng)
    s = list(S(x))
    fade = 15 * np.median(q(S(x, True)[4]))
    a = lambda gd: 1 / (1 + q(gd) / fade)

    def soft(x, r, t):
        """energy without the diverging part, a drift t away from x; r = S(x, True)"""
        if t:
            r = S(x + t * (r[2] - (1 - a(r[4]))[:, None] * r[4]), True)
        return r[3] - (1 - a(r[4])) * r[5]
    R = {k: [] for k in ('E', 'u', 'g', 'x')}
    for r in range(int(rounds)):
        for _ in range(gap):
            x, s, p, _ = move(S, x, s, tau, rng, False)
        v = rng.normal(size=x.shape)
        here, up, dn = S(x, True), S(x + h * v, True), S(x - h * v, True)
        R['E'].append(here[3]), R['x'].append(x.astype(np.float32))
        R['u'].append([soft(x, here, t) for t in ts])
        R['g'].append([((soft(x + h * v, up, t) - soft(x - h * v, dn, t)) / (2 * h)) ** 2 for t in ts])
        E = np.array(R['E'])
        np.savez(out, n=n, ts=ts, fade=fade, **{k: np.array(v) for k, v in R.items()})
        if r % 5 == 4 or r == int(rounds) - 1:
            print('round %d energy %.1f +- %.1f uHa/e, spread %.4f Ha, acceptance %.2f, t %.0f' % (r + 1, E.mean() / n * 1e6, E.mean(0).std() / W ** .5 / n * 1e6, E.std(), p.mean(), time.time() - t0), flush=True)


def fit(name):
    d = np.load(name)
    E, u6 = d['E'], 1e6 / int(d['n'])
    print('%d samples, energy %.1f(%.1f) uHa/e, spread %.4f Ha' % (E.size, E.mean() * u6, E.mean(0).std() / E.shape[1] ** .5 * u6, E.std()))
    for i, t in enumerate(d['ts']):
        U, G = d['u'][:, i], d['g'][:, i]
        m0 = np.median(U)

        def energy(p, s):
            T, w, u = np.exp(p[0]), np.exp(p[1]), U[:, s] - m0 - p[2]
            q = 1 + (u / w) ** 2
            f2 = np.exp(-2 * T * u / q)
            return (f2 * (E[:, s] + .5 * T * T * G[:, s] * ((1 - (u / w) ** 2) / q ** 2) ** 2)).sum() / f2.sum(), f2
        halves, gains, text = (slice(0, None, 2), slice(1, None, 2)), [], []
        for a, b in (halves, halves[::-1]):
            r = min((minimize(lambda p: energy(p, a)[0], (np.log(T), np.log(w), 0.), method='Nelder-Mead') for T in (1., 3.) for w in (.1, .3)), key=lambda r: r.fun)
            parts = np.array([energy(r.x, slice(j, None, 32))[0] - E[:, j::32].mean() for j in range(b.start, 32, 2)])
            e, f2 = energy(r.x, b)
            gains.append(((e - E[:, b].mean()) * u6, parts.std(ddof=1) / 4 * u6))
            text.append('T %.2f, w %.2f Ha, effective share of the samples %.2f' % (np.exp(r.x[0]), np.exp(r.x[1]), f2.sum() ** 2 / (f2 ** 2).sum() / f2.size))
        g = np.array(gains)
        print('drift %.2f, spread of u %.4f Ha: gain %.1f(%.1f) uHa/e on walkers not used for the fit. Settings: %s' % (t, U.std(), g[:, 0].mean(), np.hypot(*g[:, 1]) / 2, ' / '.join(text)))


if __name__ == '__main__':
    run(*sys.argv[2:]) if sys.argv[1] == 'run' else fit(*sys.argv[2:])
