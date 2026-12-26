"""What the zeros are worth: published fixed-node energies of one paper and one cell with two kinds of zeros, plane waves (SJ) and backflow (SJB).

The gain of backflow zeros is compared with two scales: the correlation energy of the infinite gas, and rs^(-3/2) hartree, the scale of the electrons'
zero-point motion (the 3D plasma frequency is sqrt(3) times that). Printed per polarization and density; the spread is over cell sizes and papers."""
import collections

import numpy as np

import load
from heg_table import bulk


def pairs():
    """(dimension, polarization, rs, electrons, paper) -> gain in uHa per electron and its error"""
    out = {}
    for i in load.load():
        if not i['instance_id'].startswith('HEG'):
            continue
        by = collections.defaultdict(dict)
        for r in load.rows(i):
            if r['bound_type'] == 'projected' and r['ansatz'] in ('SJ', 'SJB') and r['method'].startswith('FN'):
                by[r['reference'].split(',')[0]].setdefault(r['ansatz'], (r['energy'], r['sigma'] or 0.))
        p = i['params']
        n = p['N_up'] + p['N_dn']
        for ref, v in by.items():
            if len(v) == 2:
                out[2 if i['instance_id'].startswith('HEG2D') else 3, round(2 * (p['N_up'] - p['N_dn']) / n) / 2, float(p['rs']), n, ref] = (
                    (v['SJ'][0] - v['SJB'][0]) / n * 1e6, np.hypot(v['SJ'][1], v['SJB'][1]) / n * 1e6)
    return out


def main():
    g = collections.defaultdict(list)
    for (d, z, rs, n, ref), v in pairs().items():
        g[d, z, ref[:12], rs].append((n, *v))
    last = None
    for (d, z, ref, rs), v in sorted(g.items()):
        v = np.array(v)
        w = 1 / np.maximum(v[:, 2], 1e-9) ** 2
        m, s = (w * v[:, 1]).sum() / w.sum(), max(w.sum() ** -.5, v[:, 1].std(ddof=1) if len(v) > 1 else 0.)
        if last != (d, z, ref):
            print('%dD, polarization %g, %s, electrons: %s' % (d, z, ref, ', '.join('%d' % n for n in sorted(v[:, 0]))))
            last = d, z, ref
        c = -bulk(d, rs, z)[2] * 1e6
        print('   rs %-4g gain %7.1f(%.1f) uHa/e = %.2f(%.2f)%% of the correlation energy = %.2f(%.2f)%% of rs^(-3/2) hartree' % (rs, m, s, 100 * m / c, 100 * s / c, 1e-4 * m * rs ** 1.5, 1e-4 * s * rs ** 1.5))


if __name__ == '__main__':
    main()
