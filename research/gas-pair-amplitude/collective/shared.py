"""Corrections of the two-electron numbers that are the same in cells of every size, found together with the three-electron formula.

Every cell brings a dump of engine/matrices over the changes of theory/motion.py. The correction adds to each number of kind U, Y, S or T
    f(ln q/kF) min(1, (kF/q)^2) / kF^s        s = 0 for U, 1 for Y, 2 for S and T; f: straight lines between a few nodes,
with its own f for like and unlike spins. The formula for three electrons joins at strength 1. The curvature is sqrt(e_i e_j) S_ij with the
sampled energies e_i, because a sampled curvature matrix is not positive with a few thousand samples.

usage: shared.py fit out.txt "nodes" "lattice up down rs state q3 dump modes.txt weight" ...      one string per cell; also tests each cell with the fit of the others
       shared.py use fit.txt lattice up down rs state q3 dump modes.txt out.txt                   state + formula + correction
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../theory'))
from motion import KF, Dump, Pairs, formula, numbers, read_modes

KINDS, POWER = 'UYST', dict(U=0, Y=1, S=2, T=2)


def basis(kind, t, m, nodes, q):
    e = np.zeros(len(nodes))
    e[m] = 1
    return np.interp(np.clip(np.log(q / KF), nodes[0], nodes[-1]), nodes, e) * np.minimum(1, (KF / q) ** 2) / KF ** POWER[kind]


class Cell:
    def __init__(s, nodes, lattice, up, down, rs, state, q3, dump, file, weight=1.):
        s.name, s.n, s.weight = '%s %s+%s' % (lattice, up, down), int(up) + int(down), float(weight)
        p, D, M, P = Pairs(lattice, int(up), int(down), float(rs), state, float(q3)), Dump(dump), read_modes(file), numbers(state)
        assert [n for n, _ in M] == D.names, 'modes and dump differ'
        keys = [k for k in P if k[0] in KINDS]
        size = np.array([basis(k[0], 0, 0, [0., 1.], KF)[()] * min(1, (KF / p.q[int(k.split()[2])]) ** 2) for k in keys])
        two = [i for i, (_, d) in enumerate(M) if all(k[0] in KINDS for k in d)]
        B = np.array([[M[i][1].get(k, 0.) for i in two] for k in keys]) / size[:, None]
        C = np.zeros((len(M), len(KINDS) * 2 * len(nodes) + 1))
        for j, (kind, t, m) in enumerate((k, t, m) for k in KINDS for t in (0, 1) for m in range(len(nodes))):
            want = np.array([basis(kind, t, m, nodes, p.q[int(k.split()[2])]) if k[0] == kind and int(k.split()[1]) == t else 0. for k in keys]) / size
            C[two, j] = np.linalg.lstsq(B, want, rcond=1e-6)[0]
        C[:, -1], _ = formula(D, M, 1e-2)
        e = np.diag(D.K) / np.maximum(np.diag(D.S), 1e-300)
        e = np.clip(e, .4 * np.median(e), 5 * np.median(e))
        s.C, s.M, s.H, s.b = C, M, C.T @ (np.sqrt(np.outer(e, e)) * D.S) @ C / s.n * 1e6, 2 * D.cov @ C / s.n * 1e6

    def change(s, c):
        """forecast in uHa per electron, its error"""
        line = s.b @ c
        return line.mean() + c @ s.H @ c, line.std(ddof=1) / len(line) ** .5


def fit(cells, ridge=.02):
    H, b = sum(c.weight * c.H for c in cells), sum(c.weight * c.b.mean(0) for c in cells)
    n = len(b) - 1
    s = 1 / np.sqrt(np.maximum(np.diag(H)[:n], 1e-9))
    out = np.ones(n + 1)
    out[:n] = -s * np.linalg.solve(H[:n, :n] * np.outer(s, s) + ridge * np.eye(n), s * (b[:n] / 2 + H[:n, n]))
    return out


if __name__ == '__main__':
    a = sys.argv[2:]
    if sys.argv[1] == 'fit':
        nodes = [float(x) for x in a[1].split(',')]
        cells = [Cell(nodes, *x.split()) for x in a[2:]]
        only = np.eye(len(KINDS) * 2 * len(nodes) + 1)[-1]
        for i, c in enumerate(cells):
            rest = [d for d in cells if d.name != c.name]
            print('%-14s formula alone %6.1f(%.1f)' % ((c.name,) + c.change(only)), '| with the correction from the other sizes %6.1f(%.1f)' % c.change(fit(rest)) if rest else '',
                  '| from all %6.1f(%.1f)' % c.change(fit(cells)))
        c = fit(cells)
        with open(a[0], 'w') as o:
            o.write('nodes %s\n' % a[1])
            for i, kind in enumerate(KINDS):
                for t in (0, 1):
                    o.write('%s %d %s\n' % (kind, t, ' '.join('%.5g' % x for x in c[(2 * i + t) * len(nodes):(2 * i + t + 1) * len(nodes)])))
    else:
        lines = [l.split() for l in open(a[0])]
        nodes, f = [float(x) for x in lines[0][1].split(',')], {(l[0], int(l[1])): np.array(l[2:], float) for l in lines[1:]}
        lattice, up, down, rs, state, q3, dump, file, out = a[1:10]
        p, D, M, P = Pairs(lattice, int(up), int(down), float(rs), state, float(q3)), Dump(dump), read_modes(file), numbers(state)
        x, _ = formula(D, M, 1e-2)
        for (_, d), y in zip(M, x):
            for k, v in d.items():
                P[k] = P.get(k, 0.) + y * v
        for k in list(P):
            if k[0] in KINDS:
                t, i = map(int, k.split()[1:])
                P[k] += sum(z * basis(k[0], t, m, nodes, p.q[i]) for m, z in enumerate(f[k[0], t]))
        open(out, 'w').writelines('%s %.12g\n' % kv for kv in P.items())
