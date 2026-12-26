"""Energies of G. Pescia, S. Azadi et al., arXiv:2612.26837 (16 December 2026), tables S8, S9 and S13: neural-network states of 16 to 226 electrons at rs 30 to 150, kept in
neural_2026.csv. QMBL doesn't list them yet. They are upper bounds. The distance to the exact energy follows from the variance: 1.1(3) x variance per electron / plasma
frequency. That factor is the paper's own extrapolation to zero variance at 54 electrons and rs 100, liquid (1.0) and crystal (1.2).

    python3 gas3d/neural.py       from the folder above: the size formula on these states, and where the liquid freezes
"""
import csv, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))


def states():
    """{(cell, rs, phase): (energy, estimated exact energy, its error)}, Ha per electron"""
    out = {}
    for r in csv.DictReader(open(HERE + '/neural_2026.csv')):
        rs, e = float(r['rs']), 1e-6 * float(r['energy_uHa']); gain = float(r['variance'] or 2.9e-9) / (3 / rs ** 3) ** .5
        out[r['cell'], rs, r['phase']] = e, e - 1.1 * gain, .3 * gain
    return out


def ground():
    """{instance id: (energy, estimated exact energy, its error)} for the lower one of the two phases"""
    out = {}
    for (cell, rs, _), v in states().items():
        i = 'HEG3D/%s_%g' % (cell, rs); out[i] = min(out.get(i, v), v)
    return out


if __name__ == '__main__':
    import numpy as np
    sys.path.insert(0, os.path.dirname(HERE)); from heg import lowest; from lam import sm; from crystal import bulk_energy
    S = states(); gap = {}
    for rs in (85, 100, 105, 120, 150):
        L = [(c, v) for (c, r, phase), v in S.items() if r == rs and phase == 'fluid' and c.startswith('sc')]; N = np.array([int(c.split('_')[1]) for c, _ in L])
        shell = np.array([1e6 * (lowest('sc', n, n // 2, n // 2)[0] - 1.1049503) / rs ** 2 for n in N.tolist()]); smooth = np.array([sm(3, 'sc', n, 0., float(rs)) for n in N.tolist()])
        for name, k in (('as published', 0), ('exact', 1)):
            y = 1e6 * np.array([v[k] for _, v in L]) - smooth; A = np.c_[np.ones(len(N)), shell]; p = np.linalg.lstsq(A, y, rcond=None)[0]; miss = y - A @ p
            print('rs %-3g %-12s liquid, infinite size %.1f   weight of the shell term %.2f   misses %s' % (rs, name, *p, ' '.join('%d: %+.1f' % v for v in zip(N, miss)) if len(N) > 2 else '(two cells)'))
        gap[rs] = 1e6 * bulk_energy(rs) - p[0]; print('        crystal, infinite size %.1f, crystal - liquid %+.1f' % (1e6 * bulk_energy(rs), gap[rs]))
    x = np.array(sorted(gap)); y = np.array([gap[r] for r in sorted(gap)]); fine = np.linspace(85, 120, 3501); f = np.interp(fine, x, y); k = np.abs(f).argmin()
    print('crossing at rs %.0f; 1 uHa moves it by %.1f' % (fine[k], 1 / abs(np.interp(105, x, y) - np.interp(95, x, y)) * 10))
