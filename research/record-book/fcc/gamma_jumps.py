"""Do the listed energies of the 3D fcc fluids (arXiv:2201.08743, rs 30) jump from size to size as Gamma-point energies must?

Compares the change of the energy per electron between two sizes in the listed rows with the change in own runs at the Gamma point
(gamma_runs.csv, made with heg3d.cpp, plane-wave nodes, uHa per electron). The last lines check heg3d.cpp against published
fixed-node energies of other cells. Needs ../data/qmbl.json from https://qmbl.org/api/qmbl.json."""
import collections
import csv
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STEPS = (((65, 65), (89, 89)), ((169, 0), (229, 0)), ((137, 0), (229, 0)))


def own_runs():
    """Energy and error of each cell, runs averaged with weight 1/error^2."""
    runs = collections.defaultdict(list)
    for r in csv.DictReader(open(os.path.join(HERE, 'gamma_runs.csv'))):
        for method in ('vmc', 'fixed_node'):
            runs[r['cell'], int(r['up']), int(r['down']), r['rs'], method].append((float(r[method]), float(r[method + '_err'])))
    out = {}
    for key, values in runs.items():
        e, s = np.array(values).T
        w = 1 / s**2
        out[key] = (e @ w / w.sum(), w.sum()**-0.5, e.mean(), e.std(ddof=1) / len(e)**0.5 if len(e) > 1 else np.nan)
    return out


def listed_rows():
    names = {'VMC': 'vmc', 'FN-DMC': 'fixed_node'}
    out = {}
    for x in json.load(open(os.path.join(HERE, '..', 'data', 'qmbl.json')))['instances']:
        p = x['params']
        if x['instance_id'].startswith('HEG3D/fcc_') and p['rs'] == 30:
            for r in x['rows']:
                if '2201.08743' in r['reference'] and r['ansatz'] == 'SJ':
                    n = x['n_sites']
                    out[p['N_up'], p['N_dn'], names[r['method']]] = (r['energy'] / n * 1e6, r['sigma'] / n * 1e6)
    return out


if __name__ == '__main__':
    own, listed = own_runs(), listed_rows()
    for a, b in STEPS:
        print('%d to %d electrons' % (sum(a), sum(b)))
        for method in ('vmc', 'fixed_node'):
            (e1, s1), (e2, s2) = listed[(*a, method)], listed[(*b, method)]
            (f1, t1), (f2, t2) = own['fcc', *a, '30', method][:2], own['fcc', *b, '30', method][:2]
            print('  %-10s listed %+6.1f +- %.1f   own Gamma runs %+6.1f +- %.1f' % (method, e2 - e1, np.hypot(s1, s2), f2 - f1, np.hypot(t1, t2)))
    for cell, up, down, rs, published in (('sc', 27, 0, '30', '-22808.0(8)'), ('sc', 27, 27, '20', '-31940(5), -31973(3), -31976(8)')):
        mean, err = own[cell, up, down, rs, 'fixed_node'][2:]
        print('check, %s %d+%d rs %s: own %.1f +- %.1f, published %s' % (cell, up, down, rs, mean, err, published))
