"""Curvature of the energy for collective changes, from the pair amplitudes alone, so without noise.

To leading order a change dA of the amplitudes costs sum over pairs of D dA^2 (D: excitation energy of the pair), so K_mn = sum D dA_m dA_n. For like spins dA(q) - dA(q') counts.
The three-electron terms enter through their action on two electrons (theory/three.py), which is the larger part of what they do.

usage: curvature.py changes.txt lattice N_up rs "q2max of U and Y, of S and T, Dmax of the lifts, q2max of the three-electron terms" out.npy     ranges as in theory/derive.py"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../theory'))
import three
from derive import Cell


class Pairs(Cell):
    """only the geometry of derive.Cell: stars, allowed pairs and their places"""

    def solve(s):
        inside = {tuple(v): i for i, v in enumerate(s.sea)}
        s.k = [np.array([v for v in s.sea if tuple(v + G) not in inside]) for _, G in s.stars]
        s.d = [2 * k @ np.array(G) + np.sum(np.square(G)) for k, (_, G) in zip(s.k, s.stars)]
        s.T = [np.zeros((len(k), len(k))) for k in s.k]
        s.where = -np.ones((2, len(s.near), s.up), int)
        places = [{tuple(a): i for i, a in enumerate(k)} for k in s.k]
        for n, (v, i) in enumerate(zip(s.near, s.star)):
            order = np.argsort(-np.abs(v), kind='stable')
            sign = np.where(v < 0, -1, 1)
            for e, z in enumerate((s.sea, -s.sea)):
                s.where[e, n] = [places[i].get(tuple(a), -1) for a in (z * sign)[:, order]]


def like_pairs(c, start):
    """for every final pair of like spins: places of A(q) and A(q') in the list of all amplitudes, and its weight 2 D"""
    outside, far, size = c.waves[c.up:], c.far, np.array([len(k) for k in c.k])
    P, Q, W = [], [], []
    for a in range(c.up):
        for b in range(a):
            k, l = c.sea[a], c.sea[b]
            L = k + l - outside
            q, r = outside - k, L - k
            ok = ((L ** 2).sum(1) > c.fermi) & ((q * q).sum(1) <= far) & ((r * r).sum(1) <= far)
            q, r = q[ok], r[ok]
            aq, ar = c.at[tuple(q.T)], c.at[tuple(r.T)]
            sq, sr = c.star[aq], c.star[ar]
            ok = (sq < c.nJ) & (sr < c.nJ)
            q, aq, ar, sq, sr = q[ok], aq[ok], ar[ok], sq[ok], sr[ok]
            P.append(start[sq] + c.where[0, aq, a] * size[sq] + c.where[1, aq, b])
            Q.append(start[sr] + c.where[0, ar, a] * size[sr] + c.where[1, ar, b])
            W.append(2 * ((q * q).sum(1) + q @ (k - l)))
    return np.concatenate(P), np.concatenate(Q), np.concatenate(W).astype(float)


def lift_places(c, start):
    """class of a lift, as the engine names it -> places of its amplitudes"""
    out = {}
    for i in range(c.nJ):
        G, k = np.array(c.stars[i][1]), c.k[i]
        m = len(k)
        for a in range(m):
            for e in range(m):
                K, l = k[a] + G, -k[e]
                L = l - G
                if K @ K + L @ L - k[a] @ k[a] - l @ l > c.top_lift:
                    continue
                z = L - k[a]
                one, two = sorted([(k[a] @ k[a], K @ K), (l @ l, L @ L)])
                out.setdefault((one[0], two[0], one[1], two[1], G @ G, z @ z), []).append(start[i] + a * m + e)
    return out


def curvature(changes, lattice, up, rs, top_J, top_S, top_lift, top_three):
    """names of the changes and K in Ha for the whole cell"""
    c = Pairs(lattice, up, up, rs, top_J, top_S, top_lift, rounds=0)
    size = np.array([len(k) for k in c.k[:c.nJ]])
    start = np.concatenate([[0], np.cumsum(size ** 2)])
    grids = [np.meshgrid(c.d[i], c.d[i], indexing='ij') for i in range(c.nJ)]
    basis = [c.basis(i, *grids[i]) for i in range(c.nJ)]
    unlike = np.concatenate([((x + y) * many).ravel() for (x, y), many in zip(grids, np.bincount(c.star))]).astype(float)
    p, q, like = like_pairs(c, start)
    places = lift_places(c, start)
    legs = three.Legs(c, sum(q2 <= top_three * c.scale_q * (1 + 1e-9) for q2, _ in c.stars))
    names, F = [], []
    for block in open(changes).read().split('mode ')[1:]:
        name, *lines = block.strip().split('\n')
        A = np.zeros((2, start[-1]))                                            # changes of the amplitudes: like, unlike spins
        x = np.zeros(2 * legs.m)
        for w in map(str.split, lines):
            if w[0] in 'UYST':
                t, i, kind = int(w[1]), int(w[2]), 'UYST'.index(w[0])
                if i < c.nJ and kind < len(basis[i]):
                    A[t, start[i]:start[i + 1]] += float(w[3]) * np.ravel(basis[i][kind])
            elif w[0] == 'L':
                A[1, places.get(tuple(map(int, w[1:7])), [])] += float(w[7])
            else:
                a, b = [int(v) // 100 * legs.n + int(v) % 100 for v in w[1:3]]
                x[legs.table[a, b] + (legs.m if w[0] == '3a' else 0)] = float(w[3])
        if x.any():
            for t, more in zip((1, 0), three.room(c, legs, x)):
                A[t] += np.concatenate([np.ravel(a) for a in more[:c.nJ]])
        names.append(name)
        F.append(np.concatenate([A[1] * np.sqrt(unlike), (A[0][p] - A[0][q]) * np.sqrt(like)]))
    F = np.array(F)
    return names, F @ F.T * c.b ** 2 / 2 / rs ** 2 / c.N ** 2


if __name__ == '__main__':
    changes, lattice, up, rs, ranges, out = sys.argv[1:7]
    names, K = curvature(changes, lattice, int(up), float(rs), *map(float, ranges.split()))
    np.save(out, K)
    print(len(names), 'changes, uHa per electron for 100% of each:', ' '.join('%s %.0f' % (n, k / 2 / int(up) * 1e6) for n, k in zip(names, np.diag(K))))
