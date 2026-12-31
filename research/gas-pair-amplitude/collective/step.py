"""One training step in the collective changes of a cell: new state = theory state + sum of x_m change_m.

Energy change of a step: -2 b.x + x.K.x, b = -cov(O, E_L) from engine/matrices. K is the noiseless curvature of curvature.py, its rows scaled so that the diagonal is the measured one; a
share of 35% follows the overlaps instead, sqrt(e_i e_j) S_ij with e_i = K_ii / S_ii, because directions that change no pair amplitude cost nothing in curvature.py although the state does
change. "three" changes no pair amplitude at all, so its curvature is the measured one.

usage: step.py folder cell out.txt [ridge] [law.txt]     cell: lattice_Nup_rs; the folder holds the files that cell.sh writes
ridge: price of a change of 100%, uHa per electron; with a law (law.py) the price is for the distance from it"""
import os
import sys

import numpy as np

import modes

SHARE = .35


def load(folder, cell, blocks=16):
    lattice, up, rs = cell.split('_')
    packed = os.path.join(folder, cell + '.npz')
    if os.path.exists(packed):                                                  # only what a law needs (law.py pack)
        d = dict(np.load(packed))
        return dict(name=cell, names=list(map(str, d.pop('names'))), lattice=lattice, N=2 * int(up), rs=float(rs), **d)
    f = os.path.join(folder, '%s_' + cell)
    lines = open(f % 'fo' + '.txt').read().split('\n')
    head = lines[0].split()                                                     # "# E energy error var/N variance samples n"
    parts = [l.split()[0] for l in lines[1:] if l]
    m = len(parts)
    a = np.fromfile(f % 'fo' + '.bin')
    half = a[:4 * m * m].reshape(2, 2, m, m)                                    # S and K, each from the two halves of the walkers
    changes = modes.read(f % 'changes' + '.txt')
    C = modes.combine(changes, parts)
    return dict(name=cell, names=[n for n, _ in changes], changes=changes, lattice=lattice, N=2 * int(up), rs=float(rs), S=C @ half[0].mean(0) @ C.T,
                measured=np.array([C @ k @ C.T for k in half[1]]), b=-a[4 * m * m:].reshape(blocks, m) @ C.T, E=float(head[2]), err=float(head[3]), n=float(head[7]),
                theory=np.load(f % 'fo' + '.npy'))


def add_curvature(cells):
    """K of every cell; the measured diagonal is noisy, so its ratio to theory is the median over all cells of the same density.
    Only the pair functions U are measured well enough to go far above theory: the shortest waves of like spins (U0_4.5) cost about 4 times as much as theory says"""
    for rs in {d['rs'] for d in cells}:
        same = [d for d in cells if d['rs'] == rs]
        ratio = {}
        for d in same:
            for i, n in enumerate(d['names']):
                if d['theory'][i, i] > 0:
                    ratio.setdefault(n, []).append(d['measured'][:, i, i].mean() / d['theory'][i, i])
        for d in same:
            z = np.sqrt([np.clip(np.median(ratio.get(n, [1.])), .3, 6. if n[0] == 'U' else 1.3) for n in d['names']])
            K = d['theory'] * np.outer(z, z)
            diag = np.diag(K).copy()
            if 'three' in d['names']:
                i = d['names'].index('three')
                K[i] = K[:, i] = 0
                diag[i] = d['measured'][:, i, i].mean()
            e = np.sqrt(np.maximum(diag, 0) / np.maximum(np.diag(d['S']), 1e-300))
            d['K'] = (1 - SHARE) * K + SHARE * d['S'] * np.outer(e, e)
            np.fill_diagonal(d['K'], diag)
    return cells


def solve(d, ridge, center=None):
    """the step x, its forecast with error, and the gain that the step from one half of the walkers has on the other half (uHa per electron)"""
    unit = 1e6 / d['N']
    c = np.zeros(len(d['names'])) if center is None else center
    R = np.eye(len(c)) * ridge / unit
    H = d['K'] + R
    x = np.linalg.solve(H, d['b'].mean(0) + R @ c)
    y = d['b'] @ x
    test = 0
    for one, two in ((d['b'][:8], d['b'][8:]), (d['b'][8:], d['b'][:8])):
        z = np.linalg.solve(H, one.mean(0) + R @ c)
        test += .5 * (-2 * z @ two.mean(0) + z @ d['K'] @ z) * unit
    return x, (-2 * y.mean() + x @ d['K'] @ x) * unit, 2 * y.std(ddof=1) / len(y) ** .5 * unit, test


def move(state, changes, x, out, note):
    """writes state + sum of x[name] * change[name]"""
    p = modes.numbers(state)
    head = open(state).readline().rstrip()
    for name, lines in changes:
        for w in map(str.split, lines):
            p[tuple(w[:-1])] = p.get(tuple(w[:-1]), 0.) + x.get(name, 0.) * float(w[-1])
    open(out, 'w').write(head + note + '\n' + ''.join(modes.line(k, v) + '\n' for k, v in p.items()))


if __name__ == '__main__':
    folder, cell, out = sys.argv[1:4]
    law = sys.argv[5] if len(sys.argv) > 5 else None
    d = add_curvature([load(folder, cell)])[0]
    center = None
    if law:
        from law import at, read
        center = np.array([at(read(law), d['rs']).get(n, 0.) for n in d['names']])
    x, forecast, error, test = solve(d, float(sys.argv[4]) if len(sys.argv) > 4 else 10., center)
    move(os.path.join(folder, 'theory_' + cell + '.txt'), d['changes'], dict(zip(d['names'], x)), out, ', then one step in %d collective changes' % len(x) + (' from a law of other cells' if law else ''))
    print('%s E %.7f +- %.7f, forecast %.1f +- %.1f uHa per electron, by halves %.1f, largest changes:' % (cell, d['E'], d['err'], forecast, error, test),
          ' '.join('%s %.2f' % (n, a) for n, a in sorted(zip(d['names'], x), key=lambda z: -abs(z[1]))[:12]))
