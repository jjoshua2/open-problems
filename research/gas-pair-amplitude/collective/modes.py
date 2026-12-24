"""Collective changes of a state, for training with about 40 numbers instead of hundreds.

Every kind of term (U, Y, S, T, for unlike and like spins) times smooth functions of the wave number, the lifts times functions of their energy, the three-electron terms as a whole.
Each change is written like a state file after a line "mode name"; engine/matrices and engine/train read such a file as groups "@file".

usage: modes.py lattice N rs state.txt changes.txt"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../theory'))
from derive import CELLS, KF, contact, key, vectors

NODES = dict(U=[.55, .85, 1.2, 1.6, 2.2, 3., 4.5], Y=[.55, .85, 1.2, 1.8, 2.6], S=[.55, .95, 1.6], T=[.55, .95, 1.6], L=[.7, 1.5, 3.])      # wave numbers in kF, for the lifts L energies in kF^2 / 2


def hats(x, nodes):
    """functions of ln x that are 1 at one node, 0 at the others, straight in between and constant outside; they add up to 1"""
    x = np.clip(np.log(x), np.log(nodes[0]), np.log(nodes[-1]))
    return np.array([np.interp(x, np.log(nodes), e) for e in np.eye(len(nodes))])


def wave_numbers(lattice, N, count):
    """lengths of the first stars of the cell, and the cell's edge (units of rs)"""
    edge = (4 * np.pi * N * CELLS[lattice] / 3) ** (1 / 3)
    top = 8
    while True:
        stars = sorted({key(v) for v in vectors(lattice, top) if any(v)})
        if len(stars) > count + 1:
            return 2 * np.pi / edge * np.sqrt([s[0] for s in stars[:count]]), edge
        top *= 1.5


def modes(lattice, N, rs, state, nodes=NODES):
    """list of (name, lines of a state file)"""
    lines = [l.split() for l in open(state) if l[0] in 'UYSTL3']
    q, edge = wave_numbers(lattice, N, 1 + max(int(l[2]) for l in lines if l[0] == 'U'))
    radius = edge * {1: .5, 2: 3 ** .5 / 4, 4: 2 ** .5 / 4}[CELLS[lattice]]
    ct = contact(q, radius) * 3 / 4 / np.pi * rs                                # the pair function is U plus the contact term: the whole of it is changed
    out = []
    for name in 'UYST':
        for t in (1, 0):
            mine = [(int(l[2]), float(l[3])) for l in lines if l[0] == name and int(l[1]) == t]
            if not mine:
                continue
            at = np.array([i for i, _ in mine])
            f = np.array([x + ((.25 + .25 * t) * ct[i] if name == 'U' else 0) for i, x in mine])
            use = nodes[name][:max(1, np.searchsorted(nodes[name], q[at].max() / KF) + 1)]
            shapes = hats(q[at] / KF, use) if len(use) > 1 else np.ones((1, len(at)))
            for node, h in zip(use, shapes):
                if (h * abs(f)).max() > 0:
                    out.append(('%s%d_%g' % (name, t, node), ['%s %d %d %.10g' % (name, t, i, x) for i, x in zip(at, h * f) if x]))
    lifts = [l for l in lines if l[0] == 'L']
    if lifts:
        energy = np.array([int(l[3]) + int(l[4]) - int(l[1]) - int(l[2]) for l in lifts]) * (2 * np.pi / edge / KF) ** 2
        f = np.array([float(l[7]) for l in lifts])
        for node, h in zip(nodes['L'], hats(energy, nodes['L'])):
            if h.any():
                out.append(('L_%g' % node, [' '.join(l[:7]) + ' %.10g' % x for l, x in zip(lifts, h * f) if x]))
    three = [' '.join(l) for l in lines if l[0][0] == '3']
    return out + ([('three', three)] if three else [])


if __name__ == '__main__':
    lattice, N, rs, state, out = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4], sys.argv[5]
    m = modes(lattice, N, rs, state)
    open(out, 'w').write(''.join('mode %s\n%s\n' % (a, '\n'.join(b)) for a, b in m))
    print(len(m), 'changes:', ' '.join(a for a, _ in m))
