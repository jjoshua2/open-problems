"""Near-exact energies of small cells of the 3D electron gas (periodic cubes, closed shells, Gamma point), Ha per electron. Writes exact.csv.

7 electrons, all spins alike, rs 1 to 10: full diagonalization (fci.cpp) in up to 123 plane waves. What the basis leaves out is taken from coupled-cluster doubles (CCD)
in up to 2301 plane waves; the small rest, exact minus CCD, follows the perturbative triples (T).
Dense gas, 14 to 54 electrons: exact = CCD + beta (T) in the full basis (ccdt.cpp). beta tends to 1 at high density. 1/beta - 1 = c rs^p with c = .080, p = .84 for 7
electrons and c = .195, p = .87 for 14 (fitted to published transcorrelated FCIQMC energies at rs .5, 1, 2 and 5). Other sizes take the value of the same polarization
with a wide error. Dilute gas: walk.cpp, a simulation without fixed nodes, which gives two estimates (runs/walk.csv, see walk_fit.py). The error of the time step in the
first, per electron, is taken as the same in every cell of one density and proportional to step^1.5 (between the first and the second power in the runs), so all runs at a
density are extrapolated together. The second is averaged over the steps. The energy is the mean of the two, and half their difference goes into its error.
Large dilute cells: neural.py, published neural-network states and their variance. Energies marked "rough" only steady the joint fit of method_shares.py, which does better there.

    python3 gas3d/limits.py
"""
import collections, csv, os, re
import numpy as np

from neural import states

HERE = os.path.dirname(os.path.abspath(__file__))
C = collections.defaultdict(dict)                             # (N_up, N_dn, rs) -> plane waves -> HF, CCD, (T)
for l in open(HERE + '/runs/coupled_cluster.txt'):
    q = re.match(r'N (\d+) (\d+) rs (\S+) cut \d+ M (\d+) HF (\S+) MP2 \S+ CCD (\S+) T (\S+)', l)
    C[int(q[1]), int(q[2]), float(q[3])][int(q[4])] = tuple(map(float, q.groups()[4:]))
F = collections.defaultdict(dict)                             # rs -> plane waves -> energy
for l in open(HERE + '/runs/diagonalization_7.txt'):
    q = re.match(r'FCI cut \d+ M (\d+) rs (\S+) E/N (\S+)', l)
    F[float(q[2])][int(q[1])] = float(q[3])


def series(cell, col, least):
    m = np.array([k for k in sorted(C[cell]) if k > least and (col == 1 or C[cell][k][2])], float)
    return m, np.array([C[cell][int(k)][col] for k in m])


def limit(cell, col, least=250):
    """full-basis limit: the error falls as M^(-5/3) between equal spins and as 1/M between unlike ones"""
    m, y = series(cell, col, least if col == 1 else 120)
    powers = [0, -5 / 3] if not cell[1] else [0, -1, -5 / 3] if len(m) > 3 else [0, -1]
    X = m[:, None] ** np.array(powers)
    return np.linalg.lstsq(X * m[:, None], y * m, rcond=None)[0][0]


def moved(cell, col):
    """limit for 38 and 54 electrons: the basis error has the shape found for 14 electrons at the same number of plane waves per orbital"""
    small, n = (7, 7, cell[2]), cell[0]
    x, y = series(small, col, 11 * 7); x = x / 7; top = limit(small, col)
    P = lambda z: z[:, None] ** np.array([-1, -5 / 3, -7 / 3])
    c = np.linalg.lstsq(P(x) * x[:, None], (y - top) * x, rcond=None)[0]
    m, y = series(cell, col, 200)
    X = np.stack([np.ones(len(m)), P(m / n) @ c], 1)
    return np.linalg.lstsq(X * m[:, None], y * m, rcond=None)[0][0]


beta = lambda rs, two_spins: 1 / (1 + (.195 * rs ** .87 if two_spins else .080 * rs ** .84))
hf = lambda cell: next(iter(C[cell].values()))[0]


def seven(rs):
    cell = 7, 0, rs; m = [k for k in sorted(F[rs]) if k in C[cell]][-4:]
    d = np.array([F[rs][k] - hf(cell) - C[cell][k][1] for k in m]); t = np.array([C[cell][k][2] for k in m]); e = []
    for use in (slice(1, 3), slice(2, 4), slice(1, 4), slice(0, 4)):
        a, b = np.polyfit(t[use], d[use], 1); e.append(hf(cell) + limit(cell, 1) + a * limit(cell, 2) + b)
    return np.mean(e), max(np.ptp(e) / 2, 5e-7)


def dense(cell):
    up, dn, rs = cell; f = moved if up in (19, 27) and dn else limit
    ccd, t, b = f(cell, 1), f(cell, 2), beta(rs, dn)
    if (up, dn) == (7, 7):                                    # beta is known to .02 below rs 1 and to .008 above, from the errors of the published energies
        return hf(cell) + ccd + b * t, abs(t) * (.02 if rs < 1 else .008) + 3e-6
    return hf(cell) + ccd + b * t, .08 * abs(t) + (3e-5 if dn else 1e-5)


def walked():
    """energies of the simulation at zero time step, with their errors"""
    runs = [(r['instance_id'], *(float(r[k]) for k in ('step', 'decay', 'decay_sigma', 'mixed', 'mixed_sigma'))) for r in csv.DictReader(open(HERE + '/runs/walk.csv'))]; out = {}
    for rs in sorted({r[0].split('_')[-1] for r in runs}, key=float):
        here = [r for r in runs if r[0].split('_')[-1] == rs]; cells = sorted({r[0] for r in here}); n = len(cells)
        step, e, s, m, sm = np.array([r[1:] for r in here]).T; of = np.array([[r[0] == c for c in cells] for r in here], float); top = step.max()
        X = np.c_[of, (step / top) ** 1.5] / s[:, None]; V = np.linalg.inv(X.T @ X); x = V @ X.T @ (e / s); late = 1 / (of.T @ sm ** -2); y = late * (of.T @ (m / sm ** 2))
        print('rs %s: a step of %.4f lowers the first estimate by %.1f(%.1f) uHa' % (rs, top, -1e6 * x[-1], 1e6 * V[-1, -1] ** .5))
        for k, c in enumerate(cells):
            d, sd, u, su = x[k], V[k, k] ** .5, y[k], late[k] ** .5; out[c] = (d + u) / 2, np.hypot((sd + su) / 2, (d - u) / 2)
            print('    %-22s decay %.2f(%.2f)  mixed %.2f(%.2f)  mean %.2f(%.2f)' % (c, 1e6 * d, 1e6 * sd, 1e6 * u, 1e6 * su, 1e6 * out[c][0], 1e6 * out[c][1]))
    return out


if __name__ == '__main__':
    out = []
    name = lambda up, dn, rs: 'HEG3D/sc_%d_P_%d_%d_%g' % (up + dn, up, dn, rs)
    for rs in (1., 2., 5., 10.):
        out.append((name(7, 0, rs), *seven(rs), 'full diagonalization, basis error from coupled cluster'))
    for cell in sorted(C, key=lambda c: (c[0] + c[1], c[2])):
        if cell[0] == 7 and not cell[1] or not cell[1] and cell[2] > 2 or cell[0] == 19 and cell[1] and cell[2] > 2: continue
        out.append((name(*cell), *dense(cell), 'coupled cluster, triples scaled'))
    # 54 electrons: two guide states, variational and fixed-node energies (cross.py), with three times the statistical error
    out += [(name(27, 27, rs), e, s, 'rough: two guide states') for rs, e, s in ((5., -.079136, 5e-5), (10., -.054507, 2.5e-5), (20., -.032101, 1.5e-5))]
    for cell, rs in ('sc_54_P_27_27', 100), ('fcc_130_P_65_65', 30), ('fcc_130_P_65_65', 100), ('fcc_226_P_113_113', 100), ('rect-3x3x2_36_P_18_18', 87):
        out.append(('HEG3D/%s_%d' % (cell, rs), *states()[cell, rs, 'fluid'][1:], 'neural states and their variance (arXiv:2612.26837)'))
    out += [(i, e, s, ('rough: ' if s > 5e-6 else '') + 'simulation without fixed nodes') for i, (e, s) in walked().items()]
    key = lambda o: (int(o[0].split('_')[1]), float(o[0].split('_')[-1]))
    with open(HERE + '/exact.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n'); w.writerow(('instance_id', 'energy', 'sigma', 'source'))
        for i, e, s, note in sorted(out, key=key): w.writerow((i, '%.8f' % e, '%.1e' % s, note)); print('%-28s %.7f (%.0f)  %s' % (i, e, 1e7 * s, note))
