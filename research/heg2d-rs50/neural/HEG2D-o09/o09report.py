# SPDX-License-Identifier: Apache-2.0
"""O-09 report: tables, paired chain-jackknife slopes and differences vs the reference state."""
import sys
from analyze import *

FEATS = ['strength', 'charge', 'spin', 'allcharge', 'allspin']
QS = keys + ['base']

def ref_value(feature, rs):
    p0 = rescale(rs)[2]
    return {'strength': .5, 'charge': p0[0], 'spin': p0[8], 'allcharge': 1., 'allspin': 1.}[feature]

def table(feature, rs, part=SECOND):
    rows = summarize(feature, rs, part)
    v0 = ref_value(feature, rs)
    iref = int(np.argmin([abs(r['value'] - v0) for r in rows]))
    assert abs(rows[iref]['value'] - v0) < 1e-9
    out = []
    for i, r in enumerate(rows):
        d = {}
        for q in QS:
            diff = r['jack'][:, QS.index(q)] - rows[iref]['jack'][:, QS.index(q)]
            n = len(diff)
            d[q] = (n - 1) * diff.std(ddof=1) / np.sqrt(n)
        out.append(dict(r, paired_diff_se=d, is_ref=(i == iref)))
    # local slope at the reference: central difference of neighbours if symmetric, else linear fit over reliable points
    return out, iref

def slope(rows, iref, q, lo, hi):
    """Central finite-difference slope (q(hi)-q(lo))/(v_hi-v_lo) with paired chain-jackknife SE."""
    j = QS.index(q)
    dv = rows[hi]['value'] - rows[lo]['value']
    p = (rows[hi][q][0] - rows[lo][q][0]) / dv
    dj = (rows[hi]['jack'][:, j] - rows[lo]['jack'][:, j]) / dv
    n = len(dj)
    return p, (n - 1) * dj.std(ddof=1) / np.sqrt(n)

if __name__ == '__main__':
    feats = sys.argv[1:] or FEATS
    res = {}
    for f in feats:
        for rs in (30, 40, 50):
            if not (ck / f'{f}_{rs}.npz').exists():
                continue
            rows, iref = table(f, rs)
            res[f'{f}_{rs}'] = [{k: v for k, v in r.items() if k != 'jack'} for r in rows]
            print(f'== {f} rs {rs}')
            for r in rows:
                print('  %s%9.5f  M %8.2f+-%5.2f  A %8.2f+-%5.2f  G %8.2f+-%5.2f  I %7.3f+-%5.3f  base %10.2f  dI %7.3f+-%5.3f  bESS %.3f minESS %.3f pk %.3f  coef %s' % (
                    '*' if r['is_ref'] else ' ', r['value'], r['map'][0], r['map'][1], r['amplitude'][0], r['amplitude'][1],
                    r['both'][0], r['both'][1], r['interaction'][0], r['interaction'][1], r['base'][0],
                    r['interaction'][0] - rows[iref]['interaction'][0], r['paired_diff_se']['interaction'],
                    r['base_ess'], min(r['ess']), max(r['peak_chain']), np.round(r['coefficients'], 3).tolist()))
    save(HERE / ('report_' + '_'.join(feats) + '.json'), res)
