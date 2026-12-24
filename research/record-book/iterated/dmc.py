"""Fixed-node diffusion Monte Carlo with the state of N-09 as its guide.

dmc.py PARAMS.npz "NUP NDN RS" START.npz TAU WALKERS STEPS SEED OUT.npz
dmc.py trap A - TAU WALKERS STEPS SEED OUT.npz            test with a known answer, 1 per particle (ibf.Trap)

All electrons move at once. The weights are carried with a fixed trial energy, and the walkers are resampled when the weights spread.
At the end it prints the energy with the growth of the population put back over 0, 10 and 40 steps, for three lengths of the part left out."""
import sys
import time

import numpy as np

from ibf import State, Trap
from move import move, walkers


def report(tr, n, tau, u):
    for skip in (.15, .3, .5):
        q = tr[int(skip * len(tr)):]
        out = []
        for h in (0, 10, 40):
            lg = q[:, 3]
            w = lg - np.concatenate([np.full(min(h, len(lg)), lg[0]), lg[:max(0, len(lg) - h)]])
            w = np.exp(w - w.max())
            m = (w * q[:, 0]).sum() / w.sum()
            r = w * (q[:, 0] - m) / w.mean()
            b = max(1, len(r) // 20)
            k = len(r) // b
            out.append('%.*f(%.*f)' % (*[4 if u == 1 / n else 1, m * u], *[4 if u == 1 / n else 1, r[:k * b].reshape(k, b).mean(1).std(ddof=1) / k ** .5 * u]))
        print('first %d%% left out, growth put back over 0, 10, 40 steps:' % (100 * skip), *out, flush=True)


def main():
    path, cell, start, tau, W, steps, seed, out = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), sys.argv[8]
    rng, t0 = np.random.default_rng(seed), time.time()
    if path == 'trap':
        S = Trap(cell)
        n, u = S.n, 1 / S.n
        x = rng.normal(size=(W, 2 * n)) / np.sqrt(2 * S.a)
    else:
        c = cell.split()
        S = State(path, int(c[0]), int(c[1]), float(c[2]))
        n, u = S.n, 1e6 / S.n                                       # uHa per electron
        x = walkers(start, W, rng)
    s, ve = list(S(x)), []
    for i in range(40):
        x, s, p, same = move(S, x, s, tau, rng, True)
        if i >= 20:
            ve.append(s[3].mean())
    est, cut, acc = np.mean(ve), .2 * np.sqrt(n / tau), p.mean()
    print('variational %.4f, acceptance %.3f, spread of the total energy %.4f, t %.0f' % (est * u, acc, s[3].std(), time.time() - t0), flush=True)
    lw, tr = np.zeros(W), []
    for i in range(steps):
        e0 = np.clip(s[3], est - cut, est + cut)
        x, s, p, same = move(S, x, s, tau, rng, True)
        acc = .95 * acc + .05 * p.mean()
        lw -= tau * acc * (.5 * (e0 + np.clip(s[3], est - cut, est + cut)) - est)
        w = np.exp(lw - lw.max())
        lg = lw.max() + np.log(w.mean())
        w /= w.sum()
        ess = 1 / (w ** 2).sum() / W
        tr.append(((w * s[3]).sum(), p.mean(), 1 - same.mean(), lg, ess, s[3].mean()))
        if ess < .75:
            k = np.searchsorted(np.cumsum(w), (np.arange(W) + rng.uniform()) / W).clip(0, W - 1)
            x, s = x[k], [a[k] for a in s]
            lw = np.full(W, lg)
        if i % 50 == 49 or i == steps - 1:
            q = np.array(tr)
            np.savez(out, tr=q, x=x, est=est, tau=tau, n=n, W=W, ve=ve)
            print('%d  energy of the last 50 steps %.4f  acceptance %.4f  crossings %.4f  t %.0f' % (i + 1, q[-50:, 0].mean() * u, q[-50:, 1].mean(), q[-50:, 2].mean(), time.time() - t0), flush=True)
    report(np.array(tr), n, tau, u)


if __name__ == '__main__':
    main()
