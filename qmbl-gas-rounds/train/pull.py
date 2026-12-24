"""python pull.py IN.npz OUT.npz STRENGTH LIMIT: puts the pull towards the waves of the lattice into a state; the waves are the shortest reciprocal vectors of the lattice"""
import sys

from train import *


if __name__ == '__main__':
    s, inst, p = load(sys.argv[1])
    dim = p['lattice'].shape[0]
    s = dict(s)
    p = complete({**p, 'pull': np.array([float(v) for v in sys.argv[3:5]])})
    s |= {'p_' + k: v for k, v in p.items()}
    np.savez(sys.argv[2], **s)
    E, order = Engine(inst, p), p['order'][p['star'] == 0]
    x, _, _ = E.sample(p, s['x'][:512], float(s['tau']), 30, 3)
    r = x.reshape(len(x), E.n, dim) / E.rs
    z = np.where(np.arange(E.n)[:, None] < E.nup, 1.0, order[:, -1])
    Q = (abs((z * np.exp(1j * r @ order[:, :-1].T)).sum(1)) ** 2 / E.n**2).mean(1)
    R = np.random.default_rng(0).random((512, E.n, dim)) * E.cell.box
    Qr = (abs((z * np.exp(1j * R @ order[:, :-1].T)).sum(1)) ** 2 / E.n**2).mean(1)
    print(len(order), 'waves; order Q of the crystal: percentiles 0.1, 1, 10, 50, 90:', np.round(np.percentile(Q, [0.1, 1, 10, 50, 90]), 4), 'random:', np.round(np.percentile(Qr, [1, 50, 99]), 4))
