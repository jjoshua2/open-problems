"""python pull.py IN.npz OUT.npz STRENGTH LIMIT: puts the pull towards the waves of the lattice into a state. It acts on each of the shortest reciprocal vectors k of the lattice whose
q = |rho_k|^2 / n^2 is below LIMIT: chains from random starts get stuck with one or two weak waves while the others are strong. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""
import sys

from train import *

if __name__ == '__main__':
    s, inst, p = load(sys.argv[1])
    dim = p['lattice'].shape[0]
    p = complete({**p, 'pull': np.array([float(v) for v in sys.argv[3:5]])})
    np.savez(sys.argv[2], **{**s, **{'p_' + k: v for k, v in p.items()}})
    E, order = Engine(inst, p), p['order'][p['star'] == 0]
    x, _, _ = E.sample(p, s['x'][:512], float(s['tau']), 30, 3)
    z = np.where(np.arange(E.n)[:, None] < E.nup, 1.0, order[:, -1])
    q = lambda r: abs((z * np.exp(1j * r @ order[:, :-1].T)).sum(1)) ** 2 / E.n**2
    show = lambda q: np.round(np.percentile(q, [0.1, 1, 10, 50, 90]), 4)
    print(len(order), 'waves; percentiles 0.1, 1, 10, 50, 90 of q in the crystal:', show(q(x.reshape(len(x), E.n, dim) / E.rs)), 'at random:', show(q(np.random.default_rng(0).random((512, E.n, dim)) * E.cell.box)))
