"""Are the listed energies of the 3D fcc fluids (Azadi and Drummond 2022, 130 to 274 electrons) values for one boundary condition?

At one boundary condition the energy per electron jumps from size to size with the free-electron shell term. An average over many
boundary conditions follows a straight line in 1/N. This prints the scatter around that line for the variational and the fixed-node
rows, which come from the same tables of the paper."""
import collections
import json
import re

import numpy as np

QMBL = 'data/qmbl.json'


def groups():
    out = collections.defaultdict(list)
    for x in json.load(open(QMBL))['instances']:
        m = re.match(r'HEG3D/fcc_(\d+)_P_(\d+)_(\d+)_([\d.]+)$', x['instance_id'])
        if not m or int(m[1]) < 130:
            continue
        n, up, down = map(int, m.groups()[:3])
        polarization = round((up - down) / n * 4) / 4
        for r in x['rows']:
            if 'Azadi' in str(r.get('reference')) and r['method'] in ('VMC', 'FN-DMC'):
                out[polarization, float(m[4]), r['ansatz'], r['method']].append((n, r['energy'] / n * 1e6))
    return out


def scatter(points):
    n, e = np.array(sorted(points)).T
    rest = e - np.polyval(np.polyfit(1 / n, e, 1), 1 / n)
    return np.sqrt((rest**2).sum() / (len(n) - 2))


if __name__ == '__main__':
    found = {k: scatter(v) for k, v in groups().items() if len(v) >= 3}
    pairs = collections.defaultdict(list)
    for (z, rs, ansatz, method), s in sorted(found.items()):
        other = found.get((z, rs, ansatz, 'FN-DMC'))
        if method == 'VMC' and other is not None:
            pairs[z].append((s, other))
            print('polarization %.2f  rs %-4g %-4s scatter around a line in 1/N, uHa per electron: variational %6.2f  fixed node %5.2f' % (z, rs, ansatz, s, other))
    for z, v in pairs.items():
        v = np.array(v)
        print('polarization %.2f: %d groups, median variational %.2f, fixed node %.2f, variational larger in %d' % (z, len(v), *np.median(v, 0), (v[:, 0] > v[:, 1]).sum()))
