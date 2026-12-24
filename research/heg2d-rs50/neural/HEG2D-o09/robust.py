# SPDX-License-Identifier: Apache-2.0
"""O-09 robustness: I and its local slope on all chains, first half, and the uniform (even chains) / compressed (odd chains) start groups."""
from normalized import *

parts = {'second_half': SECOND, 'all': ALL, 'first_half': lambda x: x[:len(x) // 2],
         'uniform_starts': lambda x: x[::2], 'compressed_starts': lambda x: x[1::2]}

def local_I_slope(f, rs, part):
    rows, iref = table(f, rs, part)
    lo, hi = iref - 1, iref + 1
    ess_lo, ess_hi = rows[lo]['base_ess'], rows[hi]['base_ess']
    cen = slope(rows, iref, 'interaction', lo, hi)
    if min(ess_lo, ess_hi) >= .15:
        return cen, rows[iref]['interaction']
    return (one_sided(rows, iref, lo) if ess_lo >= ess_hi else one_sided(rows, iref, hi)), rows[iref]['interaction']

if __name__ == '__main__':
    res = {}
    for f in FEATS:
        for rs in (30, 40, 50):
            line = f'{f:9s} {rs}'
            res[f'{f}_{rs}'] = {}
            for name, part in parts.items():
                (s, e), I = local_I_slope(f, rs, part)
                sg = sigma(f, rs)
                res[f'{f}_{rs}'][name] = dict(I=I, dI_dv=[s, e], dI_dsigma=[s / sg, e / sg])
                line += ' | %s: I %.2f+-%.2f, dI/dsig %.2f+-%.2f' % (name, I[0], I[1], s / sg, e / sg)
            print(line)
    save(HERE / 'robust.json', res)
