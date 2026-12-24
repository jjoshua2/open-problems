"""New Gamma-point states of the 3D fluids (Q-15, another agent) against the listed fixed-node energies of the same cells.

Model: state = listed fixed-node energy (backflow zeros, an average over boundary conditions) + a(rs) x correlation energy + lambda x free-electron shell term.
a = a0 + a1 ln(rs / 60) is shared by both spin cases, lambda is one number for the balanced and one for the polarized gas: four numbers in all.
If the listed values belonged to the Gamma point, as their label says, lambda would be zero.
Writes forecasts for the cells without a new state to fluid_forecasts.csv. Needs data/fcc_gamma_targets.csv (gamma_targets.py)."""
import csv

import numpy as np

from heg_table import bulk

STATES = 'fluid_states_3d.csv'


def cells():
    """id -> (rs, spin polarization, fixed-node average, shell term, closed shell?, correlation energy), uHa per electron"""
    out = {}
    for r in csv.DictReader(open('data/fcc_gamma_targets.csv')):
        n, up, down, rs = [float(x) for x in np.array(r['instance_id'].split('_'))[[1, 3, 4, 5]]]
        z = (up - down) / n
        shift = float(r['shell_shift_uHa_per_e'])
        out[r['instance_id']] = rs, z, float(r['gamma_target_uHa_per_e']) - shift, shift / (1.3 + .3 * z * z), r['closed_shell_at_gamma'] == 'True', 1e6 * abs(float(bulk(3, rs, z)[2]))
    return out


def row(rs, z, shell, ec, drift):
    x = np.log(rs / 60)
    return [ec / 100, x * ec / 100, (1 - z * z) * shell, z * z * shell] + ([x * (1 - z * z) * shell] if drift else [])


def solve(ids, drift=False):
    a = np.array([row(C[i][0], C[i][1], C[i][3], C[i][5], drift) for i in ids])
    y = np.array([E[i] - C[i][2] for i in ids])
    p = np.linalg.lstsq(a, y, rcond=None)[0]
    miss = y - a @ p
    s2 = miss @ miss / (len(y) - len(p))
    return p, np.linalg.inv(a.T @ a) * s2, miss, s2 ** .5


if __name__ == '__main__':
    C = cells()
    E = {r['instance_id']: 1e6 * float(r['energy']) for r in csv.DictReader(open(STATES))}
    ids = list(E)
    p, cov, miss, s = solve(ids)
    e = np.diag(cov) ** .5
    print('%d states. Left above the fixed-node average: %.3f(%.3f)%% + %.3f(%.3f)%% ln(rs/60) of the correlation energy' % (len(ids), p[0], e[0], p[1], e[1]))
    print('lambda: balanced %.2f(%.2f), all spins alike %.2f(%.2f). Typical miss %.2f uHa per electron, largest %.1f' % (p[2], e[2], p[3], e[3], s, abs(miss).max()))
    a = np.array([row(C[i][0], C[i][1], 0., C[i][5], False)[:2] for i in ids])
    y = np.array([E[i] - C[i][2] for i in ids])
    m0 = y - a @ np.linalg.lstsq(a, y, rcond=None)[0]
    print('Without the shell term (listed values taken as Gamma values): typical miss %.1f, largest %.1f' % ((m0 @ m0 / (len(y) - 2)) ** .5, abs(m0).max()))
    for i in ids:
        q = solve([j for j in ids if j != i])[0]
        print('   %-24s listed fixed node %9.1f, state %9.1f, forecast from the others %+5.1f' % (i[6:], C[i][2], E[i], E[i] - C[i][2] - np.dot(row(C[i][0], C[i][1], C[i][3], C[i][5], False), q)))
    d = solve(ids, True)[0]
    with open('fluid_forecasts.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow('instance_id closed_shell forecast error listed_fixed_node_average'.split())
        for i, (rs, z, base, shell, closed, ec) in sorted(C.items(), key=lambda x: (not x[1][4], x[0].rsplit('_', 1)[0], x[1][0])):
            if i in E:
                continue
            v = np.array(row(rs, z, shell, ec, False))
            t, other = base + v @ p, base + np.dot(row(rs, z, shell, ec, True), d)
            err = float(np.sqrt(v @ cov @ v + s * s + (t - other) ** 2 + (0 if closed else 3.) ** 2 + (0 if z in (0., 1.) else .2 * shell) ** 2))
            w.writerow([i, closed, '%.1f' % t, '%.1f' % err, '%.1f' % base])
            if closed:
                print('forecast %-24s %9.1f(%.1f)' % (i[6:], t, err))
