"""python compare.py A.npz B.npz SAMPLES [--moves 8] [--walkers 512]: energies of two states of the same cell and their difference on common samples, uHa per electron.
Half of the walkers follow |psi_A|^2, half |psi_B|^2; every sample counts for both states with its share of the mixed density |psi_A|^2 / Z_A + |psi_B|^2 / Z_B (Bennett), so no weight is large where one of them has a
zero, and what the two local energies have in common drops out of the difference. Errors: jackknife over groups of walkers. Energies in single precision; those far from the median once more in double precision
(next to a zero of the determinants alone, where psi itself has none, single precision fails: about 1 of 80,000 samples). Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""
import argparse

from train import *


def mixed(l, e, own):
    """means of e[state] with the shares of the mixed density; l: log|psi| of both states at all samples, own: which state each sample came from"""
    d, n = 2 * (l[1] - l[0]), [np.sum(own == k) for k in (0, 1)]
    c, d = 0.0, d - np.median(d)
    for _ in range(60):  # c = log Z_A / Z_B of the shifted functions: the shares of A at all samples add up to its number of samples
        pb = 1 / (1 + n[0] / n[1] * np.exp(np.clip(-(d + c), -300, 300)))
        c -= (pb.sum() - n[1]) / max((pb * (1 - pb)).sum(), 1e-9) if (pb * (1 - pb)).sum() > 1e-6 else 0
    w = [(1 - pb) / n[0], pb / n[1]]
    return np.array([(v * f).sum() / v.sum() for v, f in zip(w, e)]), c


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('a')
    ap.add_argument('b')
    ap.add_argument('samples', type=int)
    ap.add_argument('--walkers', type=int, default=512)
    ap.add_argument('--moves', type=int, default=8)
    ap.add_argument('--burn', type=int, default=60)
    ap.add_argument('--seed', type=int, default=5)
    ap.add_argument('--groups', type=int, default=32)
    ap.add_argument('--save', default='')
    a = ap.parse_args()
    S = [load(f) for f in (a.a, a.b)]
    E = [Engine(i, p) for _, i, p in S]
    P, exact = [p for _, _, p in S], [Engine(i, p, 'double') for _, i, p in S]

    def energy(k, y):
        e, l = E[k].energy(P[k], y)[:2]
        d = abs(e - np.median(e))
        far = d > 8 * np.median(d)
        if far.any():
            e[far] = exact[k].energy(P[k], y[far])[0]
        return e, l

    N, n, rng, T0 = a.walkers // 2, E[0].n, np.random.default_rng(a.seed), time.time()
    x = [np.resize(s['x'], (N, s['x'].shape[1])) for s, _, _ in S]
    tau = [float(s['tau']) for s, _, _ in S]
    for i in range(a.burn // 10):
        for k in (0, 1):
            x[k], _, ac = E[k].sample(P[k], x[k], tau[k], 10, rng.integers(2**62))
            tau[k] *= np.exp(ac - 0.6)
    L, F, blocks = [], [], int(np.ceil(a.samples / (2 * N)))
    own, who = np.repeat([0, 1], N), np.tile(np.arange(N) % a.groups, 2)
    for t in range(blocks):
        for k in (0, 1):
            x[k], _, _ = E[k].sample(P[k], x[k], tau[k] / 8, 1, rng.integers(2**62), drift=0)
            x[k], _, _ = E[k].sample(P[k], x[k], tau[k], a.moves, rng.integers(2**62))
        y = np.concatenate(x)
        o = [energy(k, y) for k in (0, 1)]
        L.append([v[1] for v in o])
        F.append([v[0] / n * 1e6 for v in o])
        if t % 8 == 7 or t == blocks - 1:
            l, e = (np.concatenate(v, 1) for v in (L, F))
            o1, w1 = np.tile(own, t + 1), np.tile(who, t + 1)
            m, c = mixed(l, e, o1)
            j = np.array([mixed(l[:, w1 != g], e[:, w1 != g], o1[w1 != g])[0] for g in range(a.groups)])
            err = lambda v: np.sqrt((a.groups - 1) * v.var(0))
            raw = [e[k, o1 == k].mean() for k in (0, 1)]
            sd = [e[k, o1 == k].std() for k in (0, 1)]
            print('%d samples: A %.2f +- %.2f, B %.2f +- %.2f, B - A %.2f +- %.2f; own samples only %.2f %.2f, spread %.1f %.1f; rms change of log|psi| %.3f; t %.0f' % (
                len(o1), m[0], err(j[:, 0]), m[1], err(j[:, 1]), m[1] - m[0], err(j[:, 1] - j[:, 0]), *raw, *sd, (l[1] - l[0]).std(), time.time() - T0), flush=True)
            if a.save:
                np.savez(a.save, l=l, e=e, own=o1, who=w1)
