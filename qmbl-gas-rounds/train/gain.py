"""python gain.py STATE.npz SAMPLES [stars:wide ...]: what would the terms with the lattice around each electron gain, to second order in the step? The step as in training from one half of
the samples, its gain 2 F.c - c.D.c on the other half; with all numbers, less the same without the new ones. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import sys

from train import *

if __name__ == '__main__':
    s, inst, p = load(sys.argv[1])
    p, Ns = complete(p), int(sys.argv[2])
    E0, tau = Engine(inst, p), float(s['tau'])
    x, X, Y, e, dd, n = s['x'], [], [], [], [], E0.n
    for i in range(int(np.ceil(Ns / len(x)))):
        x, _, a = E0.sample(p, x, tau, 12, 500 + i)
        y, _, _ = E0.sample(p, x, tau, 1, 9000 + i)
        X.append(x), Y.append(y), e.append(E0.energy(p, x)[0]), dd.append(((y - x) ** 2).mean())
    X, Y, e = map(np.concatenate, (X, Y, e))
    med = np.median(e)
    w = 8 * np.median(abs(e - med))
    e, N, t2 = np.clip(e, med - w, med + w), len(e), 2 * np.mean(dd)
    print('samples', N, 'E %.2f +- %.2f sd %.1f' % (e.mean() / n * 1e6, e.std() / N**0.5 / n * 1e6, e.std() / n * 1e6), flush=True)

    def tame(a):  # as in training
        r = np.sqrt((a**2 / ((a**2).mean(0) + 1e-300)).mean(1))
        return a * np.minimum(1, 4 * np.median(r[r > 0]) / np.maximum(r, 1e-300))[:, None]

    def solve(O, dO, ridge=1e-3):
        """step from one half of the samples, its gain on the other half; mean and half the difference of both ways"""
        O, d, h, out = tame(O - O.mean(0)), tame(dO), np.arange(N) % 2 == 0, []
        for a in (h, ~h):
            F, D = [-(e[q] - e[q].mean()) @ O[q] / q.sum() for q in (a, ~a)], [d[q].T @ d[q] / q.sum() / t2 for q in (a, ~a)]
            sc = np.sqrt(np.diag(D[0])) + 1e-300
            M = D[0] / sc / sc[:, None]
            M[np.diag_indices(len(M))] += ridge
            c = np.linalg.solve(M, F[0] / sc) / sc
            out.append((2 * F[1] @ c - c @ D[1] @ c) / n * 1e6)
        return np.mean(out), abs(out[0] - out[1]) / 2

    for k in sys.argv[3:]:
        stars, wide = k.split(':')
        q = {**p, **seen(p, int(stars), float(wide))}
        E = Engine(inst, q)
        mean = E.means(q, X[:512])[0]
        q |= {f'q{r}': mean[r, p['e0'].size :] for r in range(E.rounds)}
        E = Engine(inst, q)
        O = E.run(q, X, 2)[3]
        dO = E.run(q, Y, 2)[3] - O
        old = np.ones(E.size, bool)
        for name, w in E.where.items():
            old[w] = name.rstrip('0123456789') not in ('J', 'N', 'O', 'x', 'X', 'Y')
        g0, n0 = solve(O[:, old], dO[:, old])
        for what in ('J N O x X Y', 'J N O', 'x X Y', 'J x', 'J N O x X Y @2'):
            rounds = [int(what[-1])] if '@' in what else range(E.rounds)
            use = old.copy()
            for name, w in E.where.items():
                if name.rstrip('0123456789') in what.split() and int(name[-1]) in rounds:
                    use[w] = True
            g1, n1 = solve(O[:, use], dO[:, use])
            print('%s stars, wide %s: %-16s %3d numbers gain %.2f +- %.2f (own numbers still to gain %.2f +- %.2f)' % (stars, wide, what, use.sum() - old.sum(), g1 - g0, n1, g0, n0), flush=True)
