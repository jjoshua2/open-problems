"""Pair amplitudes of a state, measured by projection on the Fermi sea, against the theory.

For the exact state <sea| H |psi> / <sea|psi> is the energy itself, whatever the reference state, and it is a sum over the waves: Hartree-Fock + sum over q of V(q)/2 (S_mix(q) - S_0(q)), S_mix = <sea| rho_q rho_-q |psi> / (N <sea|psi>).
S_mix - S_0 is the mean amplitude F(q; k, l) of the pairs that the state really has. So one run of samples gives
  1. a test of the state: projected energy minus energy (0 for the exact state)
  2. F for every star of q, like and unlike spins apart, beside the amplitude that the theory asks for and with the second kicks (derive.py, second_kicks)
  3. like spins against F(q) - F(q'), q' = L - k, of the unlike ones, which a singlet state obeys

usage: ../engine/dump sc 7 7 5 24 24 6 6 3 4 state.txt 20000 1 samples.bin
       projected.py sc 7 5 samples.bin [q2max of the waves]       closed shells, both spins alike; 20000 samples of 14 electrons take a minute. The sign of <sea|psi> averages out quickly only in small cells"""
import sys

import numpy as np

from derive import KF, Cell, key, vectors

BLOCKS = 50
EDGES = [0, .9, 1.3, 1.65, 2.05, 2.6, 3.2, 4.2, 9]     # rows of the table, q/kF


def ratio(a, w):
    """mean of a with weights w, and its deviations by blocks (their squares add up to the error squared)"""
    parts = np.array_split(np.arange(len(w)), BLOCKS)
    top, low = [np.array([(x[i].T @ w[i] if x is a else x[i].sum()) for i in parts]) for x in (a, w)]
    mean = top.sum(0) / low.sum()
    return mean, (top - np.multiply.outer(low, mean)) / low.sum()


def error(d): return np.sqrt((d ** 2).sum(0))


def sea_over_psi(cell, x, log, sign):
    """<sea|x> / <psi|x> up to a constant. Closed shells come with k and -k: cos and sin make the determinants real"""
    half = [v for v in cell.sea if tuple(v) > tuple(-v)]
    total, signs = 0., sign.copy()
    for spin in (x[:, :cell.up], x[:, cell.up:]):
        phase = cell.b * spin @ np.array(half).T
        s, l = np.linalg.slogdet(np.concatenate([np.ones(phase.shape[:2] + (1,)), 2 ** .5 * np.cos(phase), 2 ** .5 * np.sin(phase)], -1))
        total, signs = total + l, signs * s
    r = signs * np.exp(total - log - np.mean(total - log))
    return r


def structure(cell, x, top):
    """per sample and star: |rho_q|^2 / N of like spins minus its value in the Fermi sea, and the same of unlike spins; summed over the waves of the star"""
    waves = np.array([v for v in vectors(cell.lattice, top) if v > tuple(-a for a in v)])
    stars = sorted({key(v) for v in waves})
    star = np.array([stars.index(key(v)) for v in waves])
    inside = {tuple(k) for k in cell.sea}
    zero = np.array([1 - sum(tuple(k + v) in inside for k in cell.sea) / cell.up for v in waves])
    out = np.zeros((2, len(x), len(stars)))
    for n, v in enumerate(waves):
        f = np.exp(-1j * cell.b * x @ v)
        u, d = f[:, :cell.up].sum(1), f[:, cell.up:].sum(1)
        out[0, :, star[n]] += 2 * ((abs(u) ** 2 + abs(d) ** 2) / cell.N - zero[n])                      # 2: q and -q
        out[1, :, star[n]] += 4 * (u * d.conj()).real / cell.N
    return stars, out


def theory(cell, amplitude):
    """S_mix - S_0 summed over the waves of a star, (like, unlike), when unlike pairs have this amplitude F and like pairs F(q) - F(q')"""
    many = np.bincount(cell.star)
    out = np.zeros((2, len(cell.stars)))
    out[1] = [f.sum() * m for f, m in zip(amplitude, many)]
    for a, k in enumerate(cell.sea):
        for c, l in enumerate(cell.sea):
            one, two = cell.where[0, :, a], cell.where[1, :, c]
            n = np.flatnonzero((one >= 0) & (two >= 0))
            swapped = l - k - cell.near[n]                                                              # q' = L - k
            small = np.abs(swapped).max(1) < len(cell.at) // 2
            m = np.where(small, cell.at[tuple((swapped * small[:, None]).T)], -1)
            for i, j in zip(n[m >= 0], m[m >= 0]):
                if one[j] >= 0 and two[j] >= 0:
                    p, r = cell.star[i], cell.star[j]
                    out[0, p] += amplitude[p][one[i], two[i]] - amplitude[r][one[j], two[j]]
    return out / (2 * cell.up ** 2)


if __name__ == '__main__':
    lattice, up, rs, file = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
    top = int(sys.argv[5]) if len(sys.argv) > 5 else 40
    N = 2 * up
    cell = Cell(lattice, up, up, rs, top, 6, 0)
    a = np.fromfile(file)
    a = a[:len(a) // (3 * N + 4) * (3 * N + 4)].reshape(-1, 3 * N + 4)
    x, (energy, weight, log, sign) = a[:, :3 * N].reshape(-1, N, 3), a[:, -4:].T
    r = sea_over_psi(cell, x, log, sign)
    r *= np.sign(r @ weight)
    e, de = ratio(energy, weight)
    p, dp = ratio(energy, weight * r)
    print('energy %.6f(%.0f), projected %.6f(%.0f) Ha per electron; projected minus energy %.0f(%.0f) uHa' % (e / N, error(de) / N * 1e6, p / N, error(dp) / N * 1e6, (p - e) / N * 1e6, error(dp - de) / N * 1e6))
    stars, s = structure(cell, x, top)
    exact_zero = weight * r ** 2                                                                       # the Fermi sea itself, where S - S_0 = 0: its noise is taken out
    measured = []
    for one in s:
        m, d = ratio(one, weight * r)
        z, dz = ratio(one, exact_zero)
        beta = (d * dz).sum() / (dz ** 2).sum()
        measured.append((m - beta * z, d - beta * dz))
    q = cell.b * np.sqrt([a for a, _ in stars])
    v = 1.5e6 / rs / N / q ** 2                                                                        # uHa per electron for S - S_0 = 1 at one wave
    at = np.array([cell.stars.index(k) for k in stars])
    rows = [(q / KF >= lo) & (q / KF < hi) for lo, hi in zip(EDGES[:-1], EDGES[1:])]
    asked = [t * r for t, r in zip(cell.T, cell.scale[1])]
    mean = np.array([t.mean() for t in cell.T])
    kicks = [a + d for a, d in zip(asked, cell.second_kicks([mean * cell.scale[1]])[0])]
    plain, second = theory(cell, asked), theory(cell, kicks)
    size = np.ones(len(cell.stars))                                                                    # measured / asked for unlike spins, one number for the waves of a row
    for z, lo, hi in zip(rows, EDGES[:-1], EDGES[1:]):
        if z.any():
            last = (measured[1][0][z] @ v[z]) / (plain[1][at][z] @ v[z])
        size[(cell.q / KF >= lo) & (cell.q / KF < hi)] = last
    relation = theory(cell, [a * r for a, r in zip(asked, size)])
    print('uHa per electron from the waves of a row. Unlike spins: measured, asked by the theory, asked with second kicks. Like spins: measured, F(q) - F(q\') of the asked amplitude, of the measured one')
    for z in rows + [np.ones(len(q), bool)]:
        if z.any():
            line = '%.2f-%.2f' % ((q[z] / KF).min(), (q[z] / KF).max())
            for (m, d), first, other in ((measured[1], plain[1], second[1]), (measured[0], plain[0], relation[0])):
                line += '  | %7.0f(%.0f) %7.0f %7.0f' % (m[z] @ v[z], error(d[:, z] @ v[z]), first[at][z] @ v[z], other[at][z] @ v[z])
            print(line)
