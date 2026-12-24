# SPDX-License-Identifier: Apache-2.0
"""O-09: local slopes dQ/d(feature) at the reference state, paired chain jackknife, second half of chains (size.py convention)."""
import sys
from o09report import *

def fit_slope(rows, ids, q, degree=1):
    """Weighted? plain least squares slope over selected rows, using jackknife replicates for SE."""
    j = QS.index(q)
    v = np.array([rows[i]['value'] for i in ids])
    def f(get):
        y = np.array([get(rows[i]) for i in ids])
        c = np.polyfit(v - v.mean(), y, degree)
        return c[-2]
    p = f(lambda r: r[q][0])
    n = rows[0]['jack'].shape[0]
    jk = np.array([f(lambda r, m=m: r['jack'][m, j]) for m in range(n)])
    return p, (n - 1) * jk.std(ddof=1) / np.sqrt(n)

def run(feature, rs, part=SECOND):
    rows, iref = table(feature, rs, part)
    v = [r['value'] for r in rows]
    # neighbours: symmetric pair around reference
    lo = iref - 1; hi = iref + 1
    out = dict(reference=rows[iref]['value'], central_pair=[v[lo], v[hi]])
    for q in QS:
        out['central_' + q] = slope(rows, iref, q, lo, hi)
    # wider symmetric pair where available and reliable
    if iref - 2 >= 0 and iref + 2 < len(rows):
        out['wide_pair'] = [v[iref - 2], v[iref + 2]]
        for q in QS:
            out['wide_' + q] = slope(rows, iref, q, iref - 2, iref + 2)
    # log slope d ln I / d feature
    j = QS.index('interaction')
    dv = v[hi] - v[lo]
    p = (np.log(rows[hi]['interaction'][0]) - np.log(rows[lo]['interaction'][0])) / dv
    dj = (np.log(rows[hi]['jack'][:, j]) - np.log(rows[lo]['jack'][:, j])) / dv
    n = len(dj)
    out['central_logI'] = [p, (n - 1) * dj.std(ddof=1) / np.sqrt(n)]
    out['rows'] = [dict(value=r['value'], base_ess=r['base_ess'], min_ess=min(r['ess']), peak_chain=max(r['peak_chain']),
                        base_peak_chain=r['base_peak_chain']) for r in rows]
    return out

if __name__ == '__main__':
    res = {}
    for f in sys.argv[1:] or FEATS:
        for rs in (30, 40, 50):
            if not (ck / f'{f}_{rs}.npz').exists():
                continue
            o = run(f, rs)
            res[f'{f}_{rs}'] = o
            s = lambda k: '%8.3f+-%6.3f' % tuple(o[k]) if k in o else 'n/a'
            print(f, rs, 'ref %.5f' % o['reference'], 'pair', np.round(o['central_pair'], 5).tolist(),
                  '| dI/dv', s('central_interaction'), '| dlnI/dv', s('central_logI'), '| dM/dv', s('central_map'), '| dA/dv', s('central_amplitude'),
                  '| dG/dv', s('central_both'), '| dE0/dv', s('central_base'))
            if 'wide_pair' in o:
                print('     wide pair', np.round(o['wide_pair'], 5).tolist(), '| dI/dv', s('wide_interaction'), '| dM/dv', s('wide_map'), '| dA/dv', s('wide_amplitude'), '| dE0/dv', s('wide_base'))
    save(HERE / 'slopes.json', res)
