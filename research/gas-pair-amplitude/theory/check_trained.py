"""Pair amplitude of a trained state against theory (derive.py), unlike spins: smooth part, contact term, lift and the share of the three-electron terms together, for every star and every pair of
energies. Then the three-electron numbers, summed over spin types.
usage: check_trained.py lattice N_up rs params.txt [stars to print] [q2max] [q2max of S and T] [Dmax of the lifts] [q2max of the three-electron terms]"""
import sys
import numpy as np
from derive import Cell, contact, three

lattice, up, rs, file = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]; o = [float(a) for a in sys.argv[5:]]; f = (up / 7) ** (2 / 3); show = int(o[0]) if o else 3
c = Cell(lattice, up, up, rs, o[1] if len(o) > 1 else round(24 * f), o[2] if len(o) > 2 else round(5 * f), o[3] if len(o) > 3 else 4); p = {}; need = c.amp; legs, x, _ = c.three(o[4] if len(o) > 4 else round(3 * f)); y = np.zeros(2 * legs.m)
for line in open(file):
    w = line.split()
    if w[0] == 'L': p[tuple(map(int, w[1:7]))] = float(w[7])
    elif w[0] in ('3v', '3a'): a, b = [int(v) // 100 * legs.n + int(v) % 100 for v in w[1:3]]; y[legs.table[a, b] + (legs.m if w[0] == '3a' else 0)] = float(w[3])
    elif w[0] in 'UYST' and w[1] == '1': p[w[0], int(w[2])] = float(w[3])
share = three.room(c, legs, y)[0]; ct = .5 * contact(c.q, c.radius) * 3 / 4 / np.pi * rs; fermi = (2.25 * np.pi) ** (1 / 3); total = []
print('pairs with energies d, d2 (units of (2 pi / a)^2 / 2) | trained | theory | ratio')
for i in range(c.nJ):
    G = np.array(c.stars[i][1]); k, d, A = c.k[i], c.d[i], need[i]; rows = {}
    for a in range(len(k)):
        for e in range(len(k)):
            K, l = k[a] + G, -k[e]; L = l - G; z = L - k[a]; one, two = sorted([(k[a] @ k[a], K @ K), (l @ l, L @ L)]); b = c.basis(i, d[a], d[e])
            t = sum(p.get((n, i), 0) * v for n, v in zip('UYST', b)) + ct[i] + p.get((one[0], two[0], one[1], two[1], G @ G, z @ z), 0.) + share[i][a, e]; rows.setdefault(tuple(sorted((d[a], d[e]))), []).append((t, A[a, e]))
    w = [(np.array(r).mean(0), len(r) * sum(e)) for e, r in sorted(rows.items())]; total += [(c.q[i] / fermi, t, th, n) for (t, th), n in w]
    if i < show:
        for (e, r), ((t, th), _) in zip(sorted(rows.items()), w): print('star %2d q/kF %.2f  %3d %3d | %8.4f | %8.4f | %.3f' % (i, c.q[i] / fermi, *e, t, th, t / th))
total = np.array(total)
for lo, hi in ((0, 1), (1, 1.5), (1.5, 2), (2, 3), (3, 9)):
    z = total[(total[:, 0] >= lo) & (total[:, 0] < hi)]
    if len(z): r = z[:, 1] / z[:, 2]; w = z[:, 3] * z[:, 2] ** 2; m = (w * r).sum() / w.sum(); print('q/kF %.1f to %.1f: trained / theory %.3f, spread %.3f' % (lo, hi, m, np.sqrt((w * (r - m) ** 2).sum() / w.sum())))
print('three-electron terms, star and star | v trained, theory | a trained, theory (x 1000)')
for i in range(legs.n):
    for j in range(i, legs.n):
        k = sorted({legs.table[a * legs.n + i, b * legs.n + j] for a in (0, 1) for b in (0, 1)}); print('%d %d | %7.2f %7.2f | %7.2f %7.2f' % (i, j, *[1000 * z[q].sum() for q in (np.array(k), legs.m + np.array(k)) for z in (y, x)]))
