"""How far can a published zero-variance (or zero-truncation) extrapolation be trusted as a target?

For every problem with an exact answer: the miss of the extrapolated value, against the error of the best state of the same paper and
method. A miss of 0.2 means that the extrapolation removed 80% of the remaining error."""
import collections
import math

import numpy as np

from groups import INF, byid

SPIN_HALF = ('Heisenberg', 'J1J2', 'ShastrySutherland', 'Kitaev')      # listed with Pauli matrices, shown here with S·S


def cases(smallest_error=1e-6):
    for name, rows in byid.items():
        exact = INF[name]['ex']
        if exact is None:
            continue
        unit = (0.25 if rows[0]['model'] in SPIN_HALF else 1.0) / rows[0]['N']
        for r in rows:
            if r['bt'] != 'extrapolated':
                continue
            family = r['method'].split('-')[0]
            same = [q['E'] for q in rows if q['bt'] == 'variational' and q['ref'] == r['ref'] and not q['flag'] and q['method'].split('-')[0] == family]
            if not same or (min(same) - exact['E']) * unit < smallest_error:
                continue
            sigma = math.hypot(r['s'] or 0, exact['s'] or 0) * unit
            yield name, family, str(r['ref'])[:40], (min(same) - exact['E']) * unit, (r['E'] - exact['E']) * unit, sigma


if __name__ == '__main__':
    groups = collections.defaultdict(list)
    for name, family, paper, error, miss, sigma in sorted(cases()):
        print('%-42s %-5s error of the state %.1e  miss of the extrapolation %+.1e +- %.0e  ratio %+.2f | %s' % (name, family, error, miss, sigma, miss / error, paper))
        groups[family].append((miss / error, abs(miss) / sigma if sigma else math.inf, paper))
    for family, v in groups.items():
        ratio = np.array([x[0] for x in v])
        print('%s: %d values from %d papers, median |miss| / error %.2f, nine in ten below %.2f, %d below the exact energy, %d within two of their own error bars'
              % (family, len(v), len({x[2] for x in v}), np.median(abs(ratio)), np.percentile(abs(ratio), 90), (ratio < 0).sum(), sum(x[1] < 2 for x in v)))
