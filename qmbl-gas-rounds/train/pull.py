"""python pull.py IN.npz OUT.npz STRENGTH LIMIT: puts the pull towards the waves of the lattice into a state; the waves are the shortest reciprocal vectors of the lattice"""
import sys

from train import *


def star(p, dim):
    G = 2 * np.pi * np.linalg.inv(p['lattice']).T
    m = np.stack(np.meshgrid(*[np.arange(-2, 3)] * dim, indexing='ij'), -1).reshape(-1, dim)
    m = m[[tuple(v) > (0,) * dim for v in m.tolist()]]
    g = m @ G
    k2 = (g**2).sum(1)
    use = k2 < 1.35 * k2.min()  # a stretched triangular lattice has three slightly different ones
    sign = np.prod(np.where(m % 2 == 0, 1.0, p['down']), 1)
    return np.concatenate([g, sign[:, None]], 1)[use]


if __name__ == '__main__':
    s, inst, p = load(sys.argv[1])
    dim = p['lattice'].shape[0]
    s = dict(s)
    s['p_order'], s['p_pull'] = star(p, dim), np.array([float(v) for v in sys.argv[3:5]])
    np.savez(sys.argv[2], **s)
    E = Engine(inst, {**p, 'order': s['p_order'], 'pull': s['p_pull']})
    x, _, _ = E.sample(p, s['x'][:512], float(s['tau']), 30, 3)
    r = x.reshape(len(x), E.n, dim) / E.rs
    z = np.where(np.arange(E.n)[:, None] < E.nup, 1.0, s['p_order'][:, -1])
    Q = (abs((z * np.exp(1j * r @ s['p_order'][:, :-1].T)).sum(1)) ** 2 / E.n**2).mean(1)
    R = np.random.default_rng(0).random((512, E.n, dim)) * E.cell.box
    Qr = (abs((z * np.exp(1j * R @ s['p_order'][:, :-1].T)).sum(1)) ** 2 / E.n**2).mean(1)
    print(len(s['p_order']), 'waves; order Q of the crystal: percentiles 0.1, 1, 10, 50, 90:', np.round(np.percentile(Q, [0.1, 1, 10, 50, 90]), 4), 'random:', np.round(np.percentile(Qr, [1, 50, 99]), 4))
