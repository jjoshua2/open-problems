"""Target energies for lattice cells and the 3D electron gas from what each method usually misses.

Every variational energy E of a method in a cell is written as E = X + S (C - X): X is the exact energy, C the energy of a state without correlation (mean field for the
Hubbard model, best classical order for the magnets, plane-wave Hartree-Fock for the gas) and S the share of the correlation energy that the method misses. All cells of a family are fitted at once. The
exact energies are unknowns, held to the known value where there is one, and to each other in periodic cells with the same couplings and holes, where they hardly
change with size. ln S is a sum of random parts:
    ansatz, paper          what the method misses everywhere
    cell, smooth, size     how hard the cell is: its own part, a part that is smooth in the couplings (density and polarization for the gas), and one that goes with 1/sites
    paper x size           methods lose accuracy with size at different speeds
    paper near             one paper's method in neighbouring cells
    rest                   Student distribution, so outliers count less
The published variances v enter in the same way through ln((E - X) / v), with parts for the ansatz, the couplings and a rest. The spreads of the parts are fitted by
maximum likelihood (Laplace approximation) and kept in shares_spread.csv.

    python3 method_shares.py          targets for all cells: method_shares.csv, cell_difficulty.csv, method_forecasts.csv
    python3 method_shares.py test     forecast every known cell without its own value, and without all values at its couplings: shares_test.csv
    python3 method_shares.py blind    forecast our own finished Hubbard states from three of them and all published energies: shares_blind.csv
    python3 method_shares.py learn    fit the spreads again (a minute per family)
"""
import csv, math, os, sys
from functools import lru_cache

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np
from scipy.optimize import minimize

from gas3d.cell_rpa import split
from gas3d.neural import states
from groups import INF, byid
from heg import lowest
from heg_table import bulk

FAMILIES = {'Hubbard': 30, 'J1J2': 36, 'HEG3D': 7}            # smallest cell used
UNIT = {'Hubbard': 1., 'J1J2': 4., 'HEG3D': 1.}               # rows of the magnets use Pauli matrices, targets.csv uses S.S
LARGE = {'Hubbard': 100, 'J1J2': 100, 'HEG3D': 14}            # size from which the missing share levels off
DIGITS = {'Hubbard': 6, 'J1J2': 6, 'HEG3D': 8}
FIXED_NODE = {'FN-GFMC', 'LR-DMC', 'FN-DMC', 'GFMC'}          # upper bounds too
SKIP = {'ED', 'VQE', 'HF', 'UHF', 'GHF'}
ROUGH = 'constrained path', 'rough'                            # known energies on which the fit can improve
read = lambda name: list(csv.DictReader(open(name)))
MEANFIELD = {r['instance_id']: float(r['mean_field']) for r in read('uhf.csv')}
TARGET = {r['instance_id']: r for r in read('data/targets.csv') if r['rule'] != 'method shares'}
GAS = {r['instance_id']: (float(r['energy']), float(r['sigma']), 'rough' if r['source'].startswith('rough') else 'near-exact') for r in read('gas3d/exact.csv')}
CRYSTALS = {r['instance_id'] for r in read('gas3d/crystals.csv') if '/rect' not in r['instance_id']}     # these have targets of their own
# neural-network liquids of a paper that QMBL doesn't list yet (gas3d/neural.py). Cells that QMBL doesn't have either (EXTRA) steady the curves but stay out of the tables
byid, EXTRA = dict(byid), set()
for (cell, rs, phase), (e, x, s) in states().items():
    (kind, n, _, up, down), i = cell.split('_'), 'HEG3D/%s_%g' % (cell, rs)
    if phase != 'fluid' or kind == 'fcc': continue
    if i not in byid: EXTRA.add(i)
    byid[i] = byid.get(i, []) + [dict(flag='', method='VMC', bt='variational', ansatz='neural pfaffian', ref='arXiv:2612.26837', var=None, E=e * int(n), params=dict(rs=rs, N_up=int(up), N_dn=int(down)))]
    GAS.setdefault(i, (x, s, 'near-exact'))
OWN = [(r['instance_id'], r['recipe'], float(r['energy'])) for r in read('own_states.csv')]
OWN += [(r['instance_id'], 'conditioned backflow', float(r['our_energy'])) for r in read('data/progress.csv')
        if r['our_energy'] and r['family'] == 'Hubbard' and r['instance_id'] not in {o[0] for o in OWN}]
OWN += [(r['instance_id'], 'SU(2) DMRG', float(r['our_energy'])) for r in read('data/progress.csv') if r['our_energy'] and r['family'] == 'J1J2']
OWN += [(r['instance_id'], 'refit', float(r['our_energy'])) for r in read('data/progress.csv')
        if r['our_energy'] and r['family'] == 'HEG3D' and float(r['our_sigma'] or 0) < 3e-5 and r['instance_id'] not in {o[0] for o in OWN}]

sites = lambda i: int(i.split('/')[1].split('_')[1])
par = lambda i: byid[i][0]['params']
family = lambda i: i.split('/')[0]


def width(i):
    shape = i.split('/')[1].split('_')[0]
    return min(int(v) for v in shape.split('-')[1].split('x')) if '-' in shape else round(sites(i) ** .5)


@lru_cache(None)
def uncorrelated(i):
    """energy per site (per electron for the gas) without correlation"""
    if family(i) == 'HEG3D':
        lattice, n, _, up, down, rs = i.split('/')[1].split('_')
        if lattice == 'fcc' or i in CRYSTALS: return None
        t, x = lowest(lattice, int(n), int(up), int(down)); return t / float(rs) ** 2 + x / float(rs)
    if family(i) == 'Hubbard':
        if i in MEANFIELD or sites(i) <= 400:
            return MEANFIELD.get(i)
        # periodic cells above 400 sites: the largest one computed with the same couplings and holes. From 128 sites up the value moves by at most 0.005 per site
        alike = [j for j in MEANFIELD if j in byid and '_P_' in j and '_P_' in i and sites(j) >= 128 and par(j)['U'] > 0 and place(j) == place(i)]
        return MEANFIELD[max(alike, key=sites)] if alike else None
    a, j, n = i.split('/')[1].split('_'), par(i)['J2'], sites(i)
    if a[0].startswith('square'):
        l = round(n ** .5)
        if l * l != n:
            return 4 * min(-.5 + .5 * j, -.5 * j) if a[2] == 'P' else None
        b1, b2 = (2 * l * (l - 1), 2 * (l - 1) ** 2) if a[2] == 'O' else (2 * n, 2 * n)
        return min(-b1 + j * b2, -j * b2) / n                 # Neel order or stripes
    if a[0].startswith('triangular') and a[2] == 'P':
        return 4 * min(-.375 + .75 * j, -.25 * (1 + j))       # three sublattices or stripes
    if a[0].startswith('honeycomb') and a[2] == 'P':
        return 4 * (-.375 + .75 * j)


@lru_cache(None)
def reference(i):
    """exact energy per site, its error, and where it comes from"""
    if family(i) == 'HEG3D':
        return GAS.get(i)
    exact = INF[i]['ex']
    if exact and exact['method'] in ('ED', 'AFQMC', 'DMRG', 'SSE', 'QMC'):
        return exact['E'] / sites(i), (exact['s'] or 0) / sites(i), 'exact'
    if i in TARGET and TARGET[i]['rule'] in ('near-exact reference', 'exact', 'converged tensor network'):
        u = UNIT[family(i)]
        return u * float(TARGET[i]['target']), u * float(TARGET[i]['target_sigma'] or 0), 'near-exact'
    if family(i) == 'Hubbard' and par(i)['U'] <= 4 and uncorrelated(i):
        cp = [r['E'] / sites(i) for r in byid[i] if r['method'] == 'CP-AFQMC' and not r['flag']]
        if cp:                                                # good trial state: within 1% of the correlation energy of the exact 4x4 values
            return min(cp), .01 * (uncorrelated(i) - min(cp)), 'constrained path'


@lru_cache(None)
def energies(i):
    """{(method, ansatz, paper): (energy per site, variance per site or None)} for the best variational state of each"""
    out = {}
    for r in byid[i]:
        if r['flag'] or r['method'] in SKIP or not (r['bt'] == 'variational' or r['method'] in FIXED_NODE):
            continue
        # what a DMRG state misses is set by the width of the lattice, not by the paper
        k = (r['method'], 'width %d' % width(i) if 'DMRG' in r['method'] else str(r['ansatz'])[:18], str(r['ref'])[:30])
        v = r['var'] / sites(i) if r['var'] and r['var'] > 0 and r['bt'] == 'variational' else None
        out[k] = min(out.get(k, (9e9, None)), (r['E'] / sites(i), v), key=lambda q: q[0])
    for j, recipe, e in OWN:
        if j == i:
            out[('DMRG', 'width %d' % width(i), 'ours') if family(i) == 'J1J2' else ('VMC', recipe, 'ours')] = UNIT[family(i)] * e, None
    return out


@lru_cache(None)
def place(i):
    """coordinates in which the difficulty of a cell is smooth, and the kind of lattice"""
    p = par(i)
    if family(i) == 'Hubbard':
        return 'square', (math.log(p['U']) / .5, (1 - 2 * int(i.split('/')[1].split('_')[3]) / sites(i)) / .06, p.get('t2', 0) / .2)
    if family(i) == 'HEG3D':
        return 'gas', (math.log(p['rs']) / 1., (p['N_up'] - p['N_dn']) / sites(i) / .5)
    return i.split('/')[1].split('_')[0].split('-')[0], (p['J2'] / .08,)


couplings = lambda i: (place(i)[0], *np.round(place(i)[1], 2))


def smooth(cells, others):
    P = [place(i) for i in others]
    return np.array([[(a == b) * math.exp(-.5 * sum((x - y) ** 2 for x, y in zip(u, v))) for b, v in P] for a, u in (place(i) for i in cells)])


same = lambda a, b: np.array([[float(x == y) for y in b] for x in a])
size = lambda cells: np.array([1 - LARGE[family(i)] / sites(i) for i in cells])       # what a method misses levels off with size: far more likely than growth with ln(sites)


def parts(m, c, m2, c2):
    """covariance of ln S for methods m in cells c with methods m2 in cells c2, one matrix for each part except the rest"""
    A, P = same([a[:2] for a in m], [a[:2] for a in m2]), same(m, m2)
    a, b, near = size(c), size(c2), smooth(c, c2)
    return [A, P, same(c, c2), near, np.outer(a, b), P * np.outer(a, b), P * near * np.exp(-.5 * np.subtract.outer(a, b) ** 2)]


def tied(cells):
    """precision matrices and shifts that hold exact energies together.
    Periodic lattice cells with the same couplings and holes: X - s C = e - a / w^3 + rest. e is free, w is the width of the cell, a is normal, and s takes out the
    shell effects at weak coupling. The numbers are the most likely ones for all energies.
    Gas cells with the same electrons: (C - X) / (correlation energy of the infinite gas) = a straight line in ln rs + a smooth curve of size .1 that bends over 2.7 in ln rs.
    These two numbers are the most likely ones for the exact energies of 7 and 14 electrons from rs .1 to 100.
    Balanced gas cubes of 38 electrons and more at the same density: X = Hartree-Fock + random-phase energy, both worked out in the cell, + b x shell term + c / N + e, e free
    (gas3d/cell_rpa.py). b comes from the effective masses of README.md, c from the exact energies of 14, 38 and 54 electrons"""
    P, shift, group, gas = np.zeros((len(cells),) * 2), np.zeros(len(cells)), {}, {}
    Q, move, cubes = np.zeros_like(P), np.zeros_like(shift), {}
    for k, i in enumerate(cells):
        if family(i) == 'HEG3D':
            gas.setdefault(i.rsplit('_', 1)[0], []).append(k)
            if '/sc' in i and sites(i) >= 38 and not place(i)[1][1]: cubes.setdefault(par(i)['rs'], []).append(k)
        elif i.split('/')[1].split('_')[2] in ('P', 'PA'): group.setdefault(couplings(i), []).append(k)
    for g in gas.values():
        if len(g) < 3: continue
        rs = np.array([par(cells[k])['rs'] for k in g]); x = np.log(rs); H = np.vander(x, 2); a = -np.array([bulk(3, r, .5 * place(cells[g[0]])[1][1])[2] for r in rs])
        Vi = np.linalg.inv(.1 ** 2 * np.exp(-.5 * (np.subtract.outer(x, x) / 2.7) ** 2) + 1e-8 * np.eye(len(g)))
        P[np.ix_(g, g)] = (Vi - Vi @ H @ np.linalg.inv(H.T @ Vi @ H) @ H.T @ Vi) / np.outer(a, a); shift[g] = [-uncorrelated(cells[k]) for k in g]
    for rs, g in cubes.items():
        if len(g) < 2: continue
        n = np.array([sites(cells[k]) for k in g]); f, shell = np.array([[v[0] for v in split(m // 2, m // 2, (rs,))] for m in n]).T; ec = -bulk(3, rs, 0)[2]
        b, c = np.interp(math.log(rs), np.log((1, 5, 10, 30, 100)), (.03, .11, .2, .5, 1.)), -.16 * ec * max(0, 1 - math.log10(rs) / 2)
        V = np.outer(shell, shell) * (.05 + .1 * b) ** 2 + (.05 * ec) ** 2 * np.outer(1 / n, 1 / n) + (.0015 * ec) ** 2 * np.eye(len(g))
        Vi = np.linalg.inv(V); one = Vi.sum(0); Q[np.ix_(g, g)] = Vi - np.outer(one, one) / one.sum(); move[g] = -f - b * shell - c / n
    for g in group.values():
        if len(g) < 2: continue
        n = np.array([sites(cells[k]) for k in g]); v = np.array([min(width(cells[k]), m ** .5) for k, m in zip(g, n)]) ** -3.; u = par(cells[g[0]]).get('U')
        bc = [cells[k].split('/')[1].split('_')[2] for k in g]; doped = u and abs(place(cells[g[0]])[1][1]) > .01
        if u: mean, spread, s = .7, .4 * (1 + (4 / u) ** 3), 1 / (1 + (u / 6) ** 4)
        else:                                                 # measured from 6x6 on. The stripe order beyond J2 = 0.6 has a far larger size effect than the Neel order
            mean = 4 * (np.interp(par(cells[g[0]])['J2'], (.5, .55, .6, .65, 1, 1.5), (1.5, 2, 3.8, 3.3, 4.9, 8)) if place(cells[g[0]])[0] == 'square' else .8)
            spread, s = .2 * mean, 0
        V = spread ** 2 * (same(bc, bc) + .25 * np.eye(len(g))) * np.outer(v, v) + np.diag((.15 / n) ** 2 * bool(doped) + 1e-10)
        Vi = np.linalg.inv(V); one = Vi.sum(0)
        P[np.ix_(g, g)] = Vi - np.outer(one, one) / one.sum(); shift[g] = mean * v - s * np.array([uncorrelated(cells[k]) for k in g])
    return [(P, shift), (Q, move)] if cubes else [(P, shift)]


class Shares:
    NAMES = 'ansatz', 'paper', 'cell', 'smooth', 'size', 'paper x size', 'paper near', 'rest', 'variance: ansatz', 'variance: smooth', 'variance: rest'
    START = .6, .9, .2, .45, .4, .7, .4, .2, .3, .4, .4
    TAIL = 4.                                                 # degrees of freedom of the rest

    def __init__(self, cells, spread=None, hide=(), start=None, drop=()):
        """hide: cells whose known energy is not used; drop: (method, cell) pairs left out"""
        self.cells = [i for i in cells if any((m, i) not in drop for m in energies(i))]
        at = {i: k for k, i in enumerate(self.cells)}; self.at = at
        rows = [(m, i, *ev) for i in self.cells for m, ev in energies(i).items() if (m, i) not in drop]
        self.m, self.c = [r[0] for r in rows], [r[1] for r in rows]
        self.E, self.k = np.array([r[2] for r in rows]), np.array([at[r[1]] for r in rows])
        self.q = np.array([a for a, r in enumerate(rows) if r[3]], int); self.lv = np.log([rows[a][3] for a in self.q])
        self.C = np.array([uncorrelated(i) for i in self.cells]); self.best = np.full(len(self.cells), 9e9); np.minimum.at(self.best, self.k, self.E)
        ref = [None if i in hide else reference(i) for i in self.cells]
        self.known = np.array([r is not None for r in ref])
        self.x0 = np.array([r[0] if r else 0. for r in ref]); self.sx = np.array([max(r[1], 2e-5 * abs(r[0]) if family(i) != 'HEG3D' else 1e-4 * (c - r[0])) if r else 1. for r, i, c in zip(ref, self.cells, self.C)])
        self.K = parts(self.m, self.c, self.m, self.c); s = np.ix_(self.q, self.q); self.Kv = [self.K[0][s], self.K[3][s]]
        self.ties = tied(self.cells); self.P = sum(P for P, _ in self.ties)
        self.n = len(rows); self.trust = np.ones(self.n + len(self.q)); self.spread = np.array(self.START if spread is None else spread, float)
        # ln of the distance of X below the best state
        self.u = np.log(np.where(self.known, np.maximum(self.best - self.x0, .5 * self.sx), .01 * (self.C - self.best))) if start is None else start.copy()
        self.settle(3)

    def inverse(self, spread):
        """inverse covariance of all data with the two means integrated out, and half its log determinant"""
        n, N = self.n, len(self.trust); A = np.zeros((N, N)); det = 0; self.blocks = []
        for a, b, K, w in ((0, n, self.K, spread[:8]), (n, N, self.Kv, spread[8:])):
            if a < b:
                V = sum(x * x * k for x, k in zip(w, K)) + np.diag(w[-1] ** 2 / self.trust[a:b])
                Vi = np.linalg.inv(V); one = Vi.sum(0); s = one.sum()
                A[a:b, a:b] = Vi - np.outer(one, one) / s
                det += .5 * np.linalg.slogdet(V)[1] + .5 * math.log(s); self.blocks.append((a, b, Vi, w[-1] ** 2))
        return A, det

    def data(self, u):
        d = np.exp(u); X = self.best - d; up = self.E - X[self.k] + 1e-9; full = (self.C - X)[self.k]
        return d, X, up, full, np.concatenate([np.log(up / full), np.log(up[self.q]) - self.lv])

    def solve(self, A):
        """most likely distances exp(u) of the exact energies below the best states"""
        n = len(self.cells); kk = np.concatenate([self.k, self.k[self.q]])

        def f(u):
            d, X, up, full, y = self.data(u); Ay = A @ y; e = d[self.k]
            slope = np.concatenate([e / up - e / full, (e / up)[self.q]]); z = np.where(self.known, (X - self.x0) / self.sx, 0); T = [(X + shift, P @ (X + shift)) for P, shift in self.ties]
            return (.5 * y @ Ay + np.log(up).sum() - u.sum() + .5 * (z * z).sum() + .5 * sum(t @ Pt for t, Pt in T),
                    np.bincount(kk, slope * Ay, n) + np.bincount(self.k, e / up, n) - 1 - z * d / self.sx - sum(Pt for _, Pt in T) * d)
        r = minimize(f, self.u, jac=True, method='L-BFGS-B', bounds=[(-16, 0)] * n, options=dict(maxiter=400, maxcor=30, ftol=1e-11, gtol=1e-5))
        return r.x, r.fun

    def curvature(self, u, A):
        d, X, up, full, y = self.data(u); e = d[self.k]; n, N = len(self.cells), len(y); q = e / up
        J = np.zeros((N, n)); J[np.arange(self.n), self.k] = q - e / full; J[np.arange(self.n, N), self.k[self.q]] = q[self.q]
        return J.T @ A @ J + d[:, None] * self.P * d + np.diag(np.where(self.known, (d / self.sx) ** 2, 0) + np.maximum(np.bincount(self.k, q * (1 - q), n), 0) + 1e-6)

    def loss(self, t):
        A, det = self.inverse(np.exp(t)); u, value = self.solve(A)
        return value + det + .5 * np.linalg.slogdet(self.curvature(u, A))[1] + .1 * ((t + 1) ** 2).sum()

    def learn(self, rounds=3):
        for _ in range(rounds):
            t = np.log(self.spread)
            r = minimize(self.loss, t, method='Nelder-Mead', options=dict(maxfev=260, xatol=.05, fatol=.1, initial_simplex=np.vstack([t, t + .35 * np.eye(len(t))])))
            self.spread = np.exp(r.x); self.settle(1)
        return self

    def settle(self, rounds):
        for _ in range(rounds):
            A, _ = self.inverse(self.spread); self.u, _ = self.solve(A); y = self.data(self.u)[-1]; self.mu = []
            for a, b, Vi, e2 in self.blocks:
                mu = (Vi.sum(0) @ y[a:b]) / Vi.sum(); self.mu.append(mu); D = e2 / self.trust[a:b]
                rest = D * (Vi @ (y[a:b] - mu)); left = D - D * np.diag(Vi) * D
                self.trust[a:b] = (self.TAIL + 1) / (self.TAIL + (rest ** 2 + left) / e2)
        self.y = y[:self.n]; self.X = self.best - np.exp(self.u); self.cov = np.linalg.inv(self.curvature(self.u, A))
        kinds = [set() for _ in self.cells]
        for m, k in zip(self.m, self.k): kinds[k].add(m[1])
        self.kinds = np.array([len(s) for s in kinds])

    def error(self, k):
        """half the width between the 16% and 84% points of X"""
        return (self.best[k] - self.X[k]) * math.sinh(min(math.sqrt(self.cov[k, k]), 3))

    def difficulty(self, cells):
        """ln of the factor by which a cell is harder than an average one of its family, and its error"""
        part = lambda a, b: self.spread[2] ** 2 * same(a, b) + self.spread[3] ** 2 * smooth(a, b) + self.spread[4] ** 2 * np.outer(size(a), size(b))
        k, Vi = part(cells, self.c), self.blocks[0][2]
        return k @ Vi @ (self.y - self.mu[0]), np.sqrt(np.diag(part(cells, cells) - k @ Vi @ k.T).clip(0))

    def forecast(self, method, cells, draws=600, seed=1):
        """energies that a method should reach in cells where it may not have been tried"""
        rng = np.random.default_rng(seed); m = [method] * len(cells); w = self.spread[:7] ** 2
        k = sum(a * p for a, p in zip(w, parts(m, cells, self.m, self.c))); Vi = self.blocks[0][2]
        V = sum(a * p for a, p in zip(w, parts(m, cells, m, cells))) + self.spread[7] ** 2 * np.eye(len(cells)) - k @ Vi @ k.T
        at = [self.at[i] for i in cells]; L = np.linalg.cholesky(V + 1e-9 * np.eye(len(V))); U = np.linalg.cholesky(self.cov + 1e-12 * np.eye(len(self.cov)))
        E = []
        for _ in range(draws):
            u = self.u + U @ rng.standard_normal(len(self.u)); y = self.data(u)[-1][:self.n]; mu = (Vi.sum(0) @ y) / Vi.sum()
            X = (self.best - np.exp(u))[at]; S = np.exp(mu + k @ Vi @ (y - mu) + L @ rng.standard_normal(len(cells)))
            E.append(X + S * (self.C[at] - X))
        return np.array(E)


def cells_of(name):
    # left out: 14 electrons below rs .5, where the energy is known and the one published state is far off, for reasons that say nothing about other cells
    return [i for i in byid if family(i) == name and sites(i) >= FAMILIES[name] and uncorrelated(i) is not None and par(i).get('U', 1) > 0
            and not (i in GAS and par(i)['rs'] < .5)]


def spreads():
    return {r['family']: [float(r[n]) for n in Shares.NAMES] for r in read('shares_spread.csv')} if os.path.exists('shares_spread.csv') else {}


def write(name, head, rows):
    with open(name, 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n'); w.writerow(head.split(',')); w.writerows(rows)


def learn(names):
    S = spreads()
    for name in names:
        S[name] = Shares(cells_of(name), S.get(name)).learn().spread
    write('shares_spread.csv', 'family,' + ','.join(Shares.NAMES), [[n, *('%.3f' % v for v in s)] for n, s in S.items()])


def test(names):
    """forecast the known cells: each one hidden alone, then together with all cells of the same couplings and holes"""
    out = [list(r.values()) for r in read('shares_test.csv') if family(r['instance_id']) not in names]
    for name in names:
        cells = cells_of(name); full = Shares(cells, spreads().get(name))
        for way in 'cell', 'couplings':
            z, part, wide = [], [], []
            for i in full.cells:
                if not reference(i): continue
                (r, sr, kind), c, k = reference(i), uncorrelated(i), full.at[i]; b = full.best[k]
                if b - r < 2 * sr or (b - r) / (c - r) < 1e-3: continue                  # the best state is already exact within the error
                h = Shares(cells, full.spread, [i] if way == 'cell' else [j for j in full.cells if couplings(j) == couplings(i)], full.u); x, s = h.X[k], h.error(k)
                z.append((x - r) / math.hypot(s, sr)); part.append((b - x) / (b - r)); wide.append(s / (c - r)); u = UNIT[name]
                out.append([i, way, *('%.*f' % (DIGITS[name], v / u) for v in (b, r, sr, x, s)), '%.2f' % z[-1], '%.2f' % part[-1], len(energies(i)), kind])
            z = np.array(z)
            print('%s, %d known cells, %s hidden: %d within one error, %d within two, rms %.2f errors; forecast room / true room: median %.2f, 68%% between %.2f and %.2f; '
                  'typical error %.2f%% of the correlation energy' % (name, len(z), way, (abs(z) < 1).sum(), (abs(z) < 2).sum(), (z ** 2).mean() ** .5,
                                                                      *np.quantile(part, (.5, .16, .84)), 100 * np.median(wide)))
    write('shares_test.csv', 'instance_id,hidden,best_energy,known,known_sigma,forecast,forecast_sigma,off_in_sigma,room_over_true_room,methods,kind_of_reference', out)


def blind():
    mine = 'VMC', 'conditioned backflow', 'ours'
    base = {'Hubbard/rectangular-6x16_96_P_42_8', 'Hubbard/rectangular-6x32_192_P_84_8', 'Hubbard/square_256_P_112_8'}
    cells = cells_of('Hubbard'); hide = [i for i in cells if mine in energies(i) and i not in base]
    fit = Shares(cells, spreads()['Hubbard'], drop={(mine, i) for i in hide}); hide = [i for i in hide if i in fit.at]
    out, z = [], []
    for i, e in zip(hide, fit.forecast(mine, hide).T):
        lo, mid, hi = np.quantile(e, (.16, .5, .84)); got = energies(i)[mine][0]; z.append((got - mid) / ((hi - lo) / 2))
        out.append([i, *('%.5f' % v for v in (fit.best[fit.at[i]], mid, (hi - lo) / 2, got)), '%.1f' % z[-1]])
    z = np.array(z); print('%d states: %.0f%% within one error, %.0f%% within two, rms %.2f errors, mean %+.2f' % (len(z), 100 * (abs(z) < 1).mean(), 100 * (abs(z) < 2).mean(), (z ** 2).mean() ** .5, z.mean()))
    write('shares_blind.csv', 'instance_id,listed,forecast,sigma,reached,off_in_sigma', out)


def main():
    out, hard, plan = [], [], []
    for name in FAMILIES:
        fit = Shares(cells_of(name), spreads().get(name)); u = UNIT[name]
        print('%s: %d cells, %d of them with a known energy, %d energies, %d variances; typical share %.1f%%, error/variance %.2f; ' % (
            name, len(fit.cells), fit.known.sum(), fit.n, len(fit.q), 100 * math.exp(fit.mu[0]), math.exp(fit.mu[1])) + ', '.join('%s %.2f' % v for v in zip(fit.NAMES, fit.spread)))
        for i, d, s in zip(fit.cells, *fit.difficulty(fit.cells)):
            k = fit.at[i]
            if i in EXTRA: continue
            hard.append([i, '%.2f' % math.exp(d), '%.2f' % math.exp(s), len(energies(i)), 'yes' if fit.known[k] else 'no'])
            if not fit.known[k] or reference(i)[2] in ROUGH:
                out.append([i, *('%.*f' % (DIGITS[name], v / u) for v in (fit.best[k], fit.X[k], fit.error(k))),
                            '%.2f' % (100 * (fit.best[k] - fit.X[k]) / (fit.C[k] - fit.X[k])), len(energies(i)), fit.kinds[k]])
        if name == 'Hubbard':
            still = {r['instance_id']: float(r['listed_energy'] or 'nan') for r in read('data/progress.csv') if r['verifier_can_score'] == 'True'}
            cells = [i for i in fit.cells if i in still and i.split('/')[1].split('_')[2] == 'P' and sites(i) >= 64]
            for recipe in ('conditioned backflow', 'conditioned backflow, response'):
                E = fit.forecast(('VMC', recipe, 'ours'), cells)
                for i, e in zip(cells, E.T):
                    listed = still[i]; mine = energies(i).get(('VMC', recipe, 'ours'))
                    plan.append([i, recipe, '%.5f' % listed, '%.5f' % np.median(e), '%.5f' % ((np.quantile(e, .84) - np.quantile(e, .16)) / 2), '%.2f' % (e < listed).mean(), '%.5f' % mine[0] if mine else ''])
    write('method_shares.csv', 'instance_id,best_energy,target,sigma,share_missed_percent,methods,kinds_of_state', out)
    write('cell_difficulty.csv', 'instance_id,difficulty,error_factor,methods,energy_known', hard)
    write('method_forecasts.csv', 'instance_id,recipe,listed,forecast,sigma,chance_to_beat_listed,reached', sorted(plan, key=lambda r: -float(r[5])))
    print(len(out), 'cells without a known energy, or known only from a constrained path')


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else ''
    names = sys.argv[2:] or list(FAMILIES)
    learn(names) if what == 'learn' else test(names) if what == 'test' else blind() if what == 'blind' else main()
