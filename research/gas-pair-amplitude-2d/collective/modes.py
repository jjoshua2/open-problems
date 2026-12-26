"""Collective changes of a state, for training with about 40 numbers instead of hundreds.

Every kind of term (U, Y, S, T, for unlike and like spins) times smooth functions of the wave number, the lifts times functions of their energy, and "three": stronger three-electron terms
while the pair terms make room, so that no pair amplitude changes. The longest wave of the cell has numbers of its own, "U1_first" and so on, because it alone depends on the shape of the cell.
Each change is written like a state file after a line "mode name"; engine/matrices and engine/train read such a file as groups "@file".

usage: modes.py lattice N rs state.txt strong.txt changes.txt parts.txt
  state.txt, strong.txt: theory/derive.py without and with three=1.5
  changes.txt: the collective changes; parts.txt: single numbers and groups of which they are sums, for engine/matrices, so that one run serves any choice of changes"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../theory'))
from derive import CELLS, KF, SLOPES, contact, key, vectors

NODES = dict(U=[.55, .85, 1.2, 1.6, 2.2, 3., 4.5], Y=[.55, .85, 1.2, 1.8, 2.6], S=[.55, .95, 1.6], T=[.55, .95, 1.6], L=[.7, 1.5, 3.])      # wave numbers in kF, for the lifts L energies in kF^2 / 2


def hats(x, nodes):
    """functions of ln x that are 1 at one node, 0 at the others, straight in between and constant outside; they add up to 1"""
    x = np.clip(np.log(x), np.log(nodes[0]), np.log(nodes[-1]))
    return np.array([np.interp(x, np.log(nodes), e) for e in np.eye(len(nodes))])


def wave_numbers(lattice, N, count):
    """lengths of the first stars of the cell, and the cell's edge (units of rs)"""
    edge = (np.pi * N) ** .5 if lattice == 'sq' else (4 * np.pi * N * CELLS[lattice] / 3) ** (1 / 3)
    top = 8
    while True:
        stars = sorted({key(v) for v in vectors(lattice, top) if any(v)})
        if len(stars) > count + 1:
            return 2 * np.pi / edge * np.sqrt([s[0] for s in stars[:count]]), edge
        top *= 1.5


def numbers(state):
    """numbers of a state file by name, ('U', '1', '0') and so on"""
    return {tuple(w[:-1]): float(w[-1]) for w in map(str.split, open(state)) if w and w[0][0] in 'UYSTL3F'}


def line(name, x): return ' '.join(name) + ' %.10g' % x


def strong_three(state, strong):
    """100% stronger three-electron terms with the pair terms that go with them"""
    p, q = numbers(state), numbers(strong)
    return {k: 2 * (q[k] - p[k]) for k in p}


def modes(lattice, N, rs, state, strong, nodes=NODES):
    """list of (name, lines of a state file)"""
    p = numbers(state)
    q, edge = wave_numbers(lattice, N, 1 + max(int(k[2]) for k in p if k[0] == 'U'))
    radius = edge * {1: .5, 2: 3 ** .5 / 4, 4: 2 ** .5 / 4}[CELLS[lattice]]
    flat = lattice == 'sq'
    kf = 2 ** .5 if flat else KF
    ct = contact(q, radius, flat) * rs                                # the pair function is U plus the contact term: the whole of it is changed
    first, out = [], []
    for name in 'UYST':
        for t in '10':
            mine = [k for k in p if k[:2] == (name, t)]
            if not mine:
                continue
            at = np.array([int(k[2]) for k in mine])
            f = np.array([p[k] for k in mine]) + (SLOPES[flat][int(t)] * ct[at] if name == 'U' else 0)
            use = nodes[name][:max(1, np.searchsorted(nodes[name], q[at].max() / kf) + 1)]
            shapes = hats(q[at] / kf, use) if len(use) > 1 else np.ones((1, len(at)))
            for i, k in enumerate(mine):
                if at[i] == 0 and f[i]:
                    first.append((name + t + '_first', [line(k, f[i])]))
            for node, h in zip(use, shapes):
                lines = [line(k, x) for k, i, x in zip(mine, at, h * f) if i and x]
                if lines:
                    out.append(('%s%s_%g' % (name, t, node), lines))
    return first + out + lift_groups(p, edge, kf, nodes) + ([('three', [line(k, x) for k, x in strong_three(state, strong).items()])] if any(k[0][0] == '3' for k in p) else [])


def lift_groups(p, edge, kf, nodes=NODES):
    lifts = [k for k in p if k[0] == 'L']
    if not lifts:
        return []
    energy = np.array([int(k[3]) + int(k[4]) - int(k[1]) - int(k[2]) for k in lifts]) * (2 * np.pi / edge / kf) ** 2
    return [('L_%g' % node, [line(k, x * p[k]) for k, x in zip(lifts, h) if x * p[k]]) for node, h in zip(nodes['L'], hats(energy, nodes['L'])) if h.any()]


def parts(lattice, N, state, strong):
    """every number of U, Y, S, T by itself, the lifts in groups by energy, what "three" does to the lifts, and the three-electron terms by themselves"""
    p, more = numbers(state), strong_three(state, strong)
    out = [('_'.join(k), [line(k, 1)]) for k in p if k[0] in 'UYST'] + lift_groups(p, wave_numbers(lattice, N, 1)[1], 2 ** .5 if lattice == 'sq' else KF)
    for name, kind in (('three_lifts', 'L'), ('three_alone', '3')):
        lines = [line(k, x) for k, x in more.items() if k[0][0] == kind]
        if lines:
            out.append((name, lines))
    return out


def write(changes, out): open(out, 'w').write(''.join('mode %s\n%s\n' % (n, '\n'.join(l)) for n, l in changes))


def read(f): return [(b.split('\n')[0], b.strip().split('\n')[1:]) for b in open(f).read().split('mode ')[1:]]


def combine(changes, names):
    """matrix that adds up the collective changes from the parts called names"""
    C = np.zeros((len(changes), len(names)))
    at = {n: i for i, n in enumerate(names)}
    for row, (n, lines) in zip(C, changes):
        if n[:2] == 'L_':
            row[at[n]] = 1
            continue
        for k in ('three_lifts', 'three_alone') if n == 'three' else ():
            if k in at:
                row[at[k]] = 1
        for w in map(str.split, lines):
            if w[0] in 'UYST':
                row[at['_'.join(w[:-1])]] += float(w[-1])
    return C


if __name__ == '__main__':
    lattice, N, rs, state, strong, changes, single = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), *sys.argv[4:8]
    m = modes(lattice, N, rs, state, strong)
    write(m, changes)
    write(parts(lattice, N, state, strong), single)
    print(len(m), 'changes:', ' '.join(a for a, _ in m))
