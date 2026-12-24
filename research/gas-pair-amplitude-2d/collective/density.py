"""One number for what theory misses in 2D: the pair function of both spin types gets -c S0(q) u(q)^2, backflow follows in proportion.

u: whole pair function of unlike spins, S0: structure factor of the free gas (share of the orbitals that q takes out of the Fermi sea). c = 0.17 from the forces at 18 and 26 e, rs 1 to 5 (NOTES.md).
usage: density.py lattice N_up rs theory.txt out.txt [c]"""
import os
import sys

import numpy as np

from modes import line, numbers
from derive import SLOPES, contact, key, reach, vectors


def change(up, rs, state, c=.17, lattice='sq'):
    """changes of the numbers U and Y of a state file, by name"""
    p = numbers(state)
    count = 1 + max(int(k[2]) for k in p if k[0] == 'U')
    edge = (2 * np.pi * up) ** .5
    top = 40
    while True:
        stars = sorted({key(v) for v in vectors(lattice, top) if any(v)})
        if len(stars) > count + 1:
            break
        top *= 1.5
    sea = set(sorted(vectors(lattice, up + 4), key=lambda v: (sum(x * x for x in v), v))[:up])
    q = 2 * np.pi / edge * np.sqrt([s[0] for s in stars[:count]])
    S0 = np.array([sum(tuple(a + b for a, b in zip(k, G)) not in sea for k in sea) / up for _, G in stars[:count]])
    F = reach(rs, edge / 2, True)
    u = [np.array([p['U', str(t), str(i)] for i in range(count)]) + SLOPES[True][t] * rs * contact(q, edge / 2, True, F[t]) for t in (0, 1)]
    du = -c * S0 * u[1] ** 2
    out = {}
    for t in (0, 1):
        for i in range(count):
            out['U', str(t), str(i)] = du[i]
            if ('Y', str(t), str(i)) in p:
                out['Y', str(t), str(i)] = p['Y', str(t), str(i)] * np.clip(du[i] / u[t][i], 0, 1)
    return p, out


if __name__ == '__main__':
    lattice, up, rs, state, out = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4], sys.argv[5]
    c = float(sys.argv[6]) if len(sys.argv) > 6 else .17
    p, d = change(up, rs, state, c, lattice)
    open(out, 'w').write(open(state).readline().rstrip() + ', pair function minus %g S0 u^2\n' % c + ''.join(line(k, v + d.get(k, 0.)) + '\n' for k, v in p.items()))
