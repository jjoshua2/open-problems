"""python contact.py STATE.npz... [--walkers 512]: is a state right where two electrons are close? The closest pair of each walker, of equal and of opposite spins, is put at a distance r along its line, and the
median local energy there is compared with the median of the walkers as they are (uHa per electron). A good state is flat within a few hundred down to 0.2 rs. Training cannot see what lies beyond its window
(`--window` of train.py), so a state can go wrong there while its energy seems to improve. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import argparse

from engine import *
from train import load

R = (0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8)


def closer(E, x, to, equal):
    """the walkers x with their closest pair of equal (or opposite) spins at the distance `to` (rs)"""
    n, w = E.n, np.arange(len(x))
    X = x.reshape(len(x), n, E.dim) / E.rs
    d, r2 = E.cell.nearest(X[:, :, None] - X[:, None], np)
    up = np.arange(n) < E.nup
    r2 = np.where(((up[:, None] == up) == equal) & ~np.eye(n, dtype=bool), r2, np.inf)
    i, j = np.unravel_index(r2.reshape(len(x), -1).argmin(1), (n, n))
    move = d[w, i, j] * (1 - to / np.sqrt(r2[w, i, j]))[:, None] / 2
    X = X.copy()
    X[w, i] -= move
    X[w, j] += move
    return X.reshape(len(x), -1) * E.rs


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('states', nargs='+')
    ap.add_argument('--walkers', type=int, default=512)
    a = ap.parse_args()
    for f in a.states:
        s, inst, p = load(f)
        E = Engine(inst, p, 'double')
        x = E.sample(p, s['x'][: a.walkers], float(s['tau']), 6, 1)[0]
        unit = 1e6 / E.n
        e0 = np.median(E.energy(p, x)[0])
        for equal in (True, False) if E.nup < E.n else (True,):
            out = [np.median(E.energy(p, closer(E, x, r, equal))[0]) - e0 for r in R]
            print(os.path.basename(f), 'equal spins   ' if equal else 'opposite spins', ' '.join(f'{r}: {v * unit:.0f}' for r, v in zip(R, out)), flush=True)
