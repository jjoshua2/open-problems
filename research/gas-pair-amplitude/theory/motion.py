"""Motion of three electrons from the wave equation, no fitted number.

Write the exact state as a sum over permutations of plane waves times exp(Phi). Electron i gets the momentum G from j and H from k.
The pair terms of Phi alone leave (grad_i phi_ij).(grad_i phi_ik) in the wave equation. It is cancelled by a term of three electrons,

    Phi3 = - F(k_i, k_j; G) F(k_i, k_k; H) G.H / E3,

F: pair amplitude that the state already has (its numbers U, Y, S, T), E3: kinetic energy that the three electrons gain, plus what the
charge of each wave costs, sqrt(e^2 + 3 rs) - e with e = q^2/2S0. It holds for any momenta, also when an orbital on the way is occupied.
Its constant part gives the numbers 3v and 3a, its first order in the momenta 3r (and 3d), the second order 3z. They are fitted to it
over random triples of the cell with exchange, weight E3. Use constant part and motion together: each alone changes the mean amplitude.

A part of the new term only repeats what the two-electron numbers do. It is taken out by overlaps of the state, no energy is used:

    motion.py modes lattice N_up N_dn rs state.txt q3 modes.txt [all=1]   q3: largest q^2 of the waves, about 4 kF^2, in units of (2 pi/L)^2;
                                                                          all=1 for a trained state: its three-electron terms stay as they are
    engine/matrices lattice N_up N_dn rs <ranges> state.txt dump 2000 @modes.txt 95 4       (q3 again as the fifth range)
    motion.py build dump modes.txt state.txt out.txt                 also prints the energy that the sampled forces forecast"""
import sys
import numpy as np
import scipy.sparse as sp
from derive import CELLS, KF, contact, key, vectors

ORDERS = (((0, 1, 2), 1), ((1, 0, 2), -1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 2, 0), 1), ((2, 0, 1), 1))
KINDS = 'UYST'


def numbers(file):
    """name -> value of a state file, in the order of the file"""
    return {' '.join(w[:-1]): float(w[-1]) for w in map(str.split, open(file)) if w and w[0] != '#'}


class Pairs:
    """pair amplitude F of a state file; momenta are integer vectors in units of b"""

    def __init__(s, lattice, up, down, rs, file, q3):
        s.lattice, s.up, s.down, s.rs, s.N = lattice, up, down, rs, up + down
        cells = CELLS[lattice]
        edge = (4 * np.pi * s.N * cells / 3) ** (1 / 3)
        s.b, s.unit = 2 * np.pi / edge, cells ** (2 / 3)
        radius = edge * {1: .5, 2: 3 ** .5 / 4, 4: 2 ** .5 / 4}[cells]
        far = 200 * s.unit
        near = [v for v in vectors(lattice, far) if any(v)]
        s.stars = sorted({key(v) for v in near})
        index = {k: i for i, k in enumerate(s.stars)}
        s.near, s.star = np.array(near), np.array([index[key(v)] for v in near])
        size = 2 * int(np.sqrt(far)) + 6
        s.at, s.half = -np.ones((size,) * 3, int), size // 2
        s.at[tuple(s.near.T)] = np.arange(len(near))
        s.q = s.b * np.sqrt([q2 for q2, _ in s.stars])
        waves = np.array(sorted(vectors(lattice, far), key=lambda v: (sum(x * x for x in v), v)))
        s.sea = waves[:up]
        s.fermi = int((s.sea ** 2).sum(1).max())
        s.n = sum(q2 <= q3 * s.unit * (1 + 1e-9) for q2, _ in s.stars)
        s.f = np.zeros((2, len(s.stars), 4))
        s.f[:, :, 0] = np.array([.25, .5])[:, None] * contact(s.q, radius) * 3 / 4 / np.pi * rs
        for name, x in numbers(file).items():
            w = name.split()
            if w[0] in KINDS:
                s.f[int(w[1]), int(w[2]), KINDS.index(w[0])] += x
        s.R = s.near[s.star < s.n]
        inside = {tuple(k) for k in s.sea}
        s.S0 = np.array([1 - sum(tuple(k + np.array(G)) in inside for k in s.sea) / up for _, G in s.stars])

    def which(s, v):
        big = np.abs(v).max(-1) >= s.half
        w = np.where(big[..., None], 0, v)
        i = s.at[w[..., 0], w[..., 1], w[..., 2]]
        return np.where(big | (i < 0), -1, s.star[i])

    def inside(s, v):
        return (v * v).sum(-1) <= s.fermi

    def F(s, t, k, l, G, i):
        """k -> k + G, l -> l - G; t: 0 like, 1 unlike spins; i: star of G"""
        q = np.sqrt(np.maximum((G * G).sum(-1), 1))
        x, y = s.b * (k * G).sum(-1) / q, -s.b * (l * G).sum(-1) / q
        f = s.f[t, np.maximum(i, 0)]
        return np.where(i >= 0, f[..., 0] + f[..., 1] * (x + y) - f[..., 2] * (x * x + y * y) + f[..., 3] * x * y, 0.)


class Motion:
    """numbers 3v, 3a, 3r, 3d, 3z that hold as much as they can of the formula"""

    def __init__(s, pairs, screen=1.):
        s.p, n = pairs, pairs.n
        s.nf = nf = (2 if pairs.down else 1) * n
        s.pairs = [(a, b) for a in range(nf) for b in range(a, nf)]
        s.sym, m = np.zeros((nf, nf), int), len(s.pairs)
        for k, (a, b) in enumerate(s.pairs):
            s.sym[a, b] = s.sym[b, a] = k
        s.count = dict(v=m, a=m, r=nf * nf, d=nf * nf, z=m)
        s.at = dict(zip(s.count, np.cumsum([0, *s.count.values()])))
        s.size = sum(s.count.values())
        e = pairs.q ** 2 / 2 / pairs.S0
        s.shift = screen * (np.sqrt(e * e + 3 * pairs.rs) - e)

    def rows(s, O, F, spin):
        """for triples O -> F: the amplitude asked for, and what each number adds to it"""
        p, n, nf, N = s.p, s.p.n, s.nf, len(O)
        I, J, X, need, ways = [], [], [], np.zeros(N), np.zeros(N)
        gain = p.b ** 2 / 2 * ((F * F).sum((1, 2)) - (O * O).sum((1, 2)))
        dot = lambda a, b: (a * b).sum(-1)
        for q, g in ORDERS:
            if any(spin[q[x]] != spin[x] for x in range(3)):
                continue
            for i in range(3):
                j, o = [x for x in range(3) if x != i]
                k, l, m = O[:, i], O[:, j], O[:, o]
                G, H = l - F[:, q[j]], m - F[:, q[o]]
                t, u = int(spin[i] != spin[j]), int(spin[i] != spin[o])
                a, b, c = p.which(G), p.which(H), p.which(G + H)
                ok = (a >= 0) & (b >= 0) & (c >= 0)
                gg, hh = np.sqrt(np.maximum(dot(G, G), 1)), np.sqrt(np.maximum(dot(H, H), 1))
                E = gain + sum(s.shift[np.maximum(x, 0)] for x in (a, b, c))
                need -= np.where(ok, g * p.F(t, k, l, G, a) * p.F(u, k, m, H, b) * dot(G, H) * p.b ** 2 / E, 0.)
                w = np.nonzero(ok & (a < n) & (b < n))[0]
                f1, f2 = t * n + a[w], u * n + b[w]
                cos = (dot(G, H) / gg / hh)[w]
                x1, x2 = (p.b * dot(k - l, G) / gg)[w], (p.b * dot(k - m, H) / hh)[w]
                y1, y2 = (p.b * dot(k, G) / gg)[w], (p.b * dot(k, H) / hh)[w]
                two, h = np.where(f1 == f2, 2., 1.) * g, s.sym[f1, f2]
                for name, col, x in (('v', h, -two * cos), ('a', h, two), ('z', h, two * y1 * y2),
                                     ('r', f1 * nf + f2, g * cos * x1), ('r', f2 * nf + f1, g * cos * x2),
                                     ('d', f1 * nf + f2, g * y1), ('d', f2 * nf + f1, g * y2)):
                    I.append(w), J.append(s.at[name] + col), X.append(x)
                ways[w] += 1
        return need, sp.csr_matrix((np.concatenate(X), (np.concatenate(I), np.concatenate(J))), shape=(N, s.size)), ways, gain

    def fit(s, count=100000, batch=10000, seed=1):
        p, rng = s.p, np.random.default_rng(seed)
        s.A, s.B, s.total = np.zeros((s.size,) * 2), np.zeros(s.size), 0.
        for spin in (((0, 0, 1), (0, 0, 0)) if p.down else ((0, 0, 0),)):
            for _ in range(int(-(-count // batch))):
                O = p.sea[rng.integers(p.up, size=(batch, 3))]
                G, H = p.R[rng.integers(len(p.R), size=(2, batch))]
                F, i, at = O.copy(), rng.integers(3, size=batch), np.arange(batch)
                F[at, i] += G + H
                F[at, (i + 1) % 3] -= G
                F[at, (i + 2) % 3] -= H
                ok = ~p.inside(F).any(1)
                for x, y in ((0, 1), (0, 2), (1, 2)):
                    if spin[x] == spin[y]:
                        ok &= (O[:, x] != O[:, y]).any(-1) & (F[:, x] != F[:, y]).any(-1)
                need, r, ways, gain = s.rows(O[ok], F[ok], spin)
                W = gain / np.maximum(ways, 1) / (2 if sum(spin) else 6) * (ways > 0)
                s.A += (r.T @ sp.diags(W) @ r).toarray()
                s.B += r.T @ (W * need)
                s.total += (W * need ** 2).sum()
        return s

    def solve(s, use='vardz', ridge=1e-3):
        """numbers by name, and the share of the amplitude that they hold"""
        ix = np.concatenate([np.arange(s.at[c], s.at[c] + s.count[c]) for c in use])
        A, b = s.A[np.ix_(ix, ix)], s.B[ix]
        d = np.sqrt(np.diag(A))
        d[d == 0] = 1
        x = np.linalg.solve(A / d / d[:, None] + ridge * np.eye(len(ix)), b / d) / d
        full, n = np.zeros(s.size), s.p.n
        full[ix] = x
        name = lambda f: f // n * 100 + f % n
        out = {}
        for c in use:
            ff = s.pairs if c in 'vaz' else [(a, b) for a in range(s.nf) for b in range(s.nf)]
            out.update({'3%s %d %d' % (c, name(a), name(b)): full[s.at[c] + k] for k, (a, b) in enumerate(ff)})
        return out, (2 * b @ x - x @ A @ x) / s.total


def smooth(p, state, step=.2):
    """changes of the two-electron numbers that are smooth in ln q: few enough to find them from about a thousand samples"""
    rows, out = [k.split() for k in numbers(state) if k[0] in KINDS], []
    for kind, scale in zip(KINDS, (0, 1, 2, 2)):
        for t in ((0, 1) if p.down else (0,)):
            star = np.array(sorted(int(r[2]) for r in rows if r[0] == kind and int(r[1]) == t))
            if not len(star):
                continue
            x = np.log(p.q[star])
            size = np.minimum(1, (KF / p.q[star]) ** 2) / KF ** scale
            centres = np.arange(x[0], min(x[-1], np.log(3.2 * KF)) + step / 2, step)
            for m, c in enumerate(centres):
                w = np.maximum(0, 1 - abs(x - c) / step)
                if m == len(centres) - 1:
                    w = np.where(x > c, np.exp(-(x - c) / step), w)
                if w.max() > .02:
                    out.append(('%s%d.%d' % (kind, t, m), {'%s %d %d' % (kind, t, i): z for i, z in zip(star, w * size) if z > 1e-6}))
    return out


def modes(lattice, up, down, rs, state, q3, out, all_numbers=False, **w):
    """file of collective changes for engine/matrices: two-electron numbers, the old three-electron terms and the formula

    State from theory: the formula takes the place of the old terms, which are one change (minus them). Trained state (all=1): the old terms
    are at their best and stay, each of their numbers is a change of its own, and the formula only adds what they can't do."""
    p = Pairs(lattice, up, down, rs, state, q3)
    f, share = Motion(p, w.get('screen', 1.)).fit(w.get('count', 100000)).solve(w.get('use', 'vardz'))
    old = {k: -x for k, x in numbers(state).items() if k[0] == '3' and k[:2] != '3c'}
    part = lambda c: {k: x for k, x in f.items() if k[1] in c}
    single = lambda kinds: [(k.replace(' ', '_'), {k: 1.}) for k in numbers(state) if k[0] in kinds and k[:2] != '3c']
    two = single(KINDS + 'LM3') if all_numbers else smooth(p, state)
    if all_numbers:
        old = {}
    with open(out, 'w') as o:
        for name, d in two + [('old', old), ('constant', part('va')), ('motion', part('r')), ('density', part('d')), ('second', part('z'))]:
            d = {k: x for k, x in d.items() if x}
            if d:
                o.write('mode %s\n' % name)
                o.writelines('%s %.9g\n' % kx for kx in d.items())
    return share, p.n


def read_modes(file):
    out = []
    for l in open(file):
        if l.startswith('mode '):
            out.append((l[5:].strip(), {}))
        elif l.strip():
            out[-1][1][' '.join(l.split()[:-1])] = float(l.split()[-1])
    return out


class Dump:
    """overlaps S, curvatures K and forces (16 blocks) from engine/matrices"""

    def __init__(s, name):
        lines = open(name + '.txt').read().splitlines()
        s.head, s.names = lines[0], [l.strip() for l in lines[1:] if l.strip()]
        m, a = len(s.names), np.fromfile(name + '.bin')
        s.S, s.K = a[:2 * m * m].reshape(2, m, m).mean(0), a[2 * m * m:4 * m * m].reshape(2, m, m).mean(0)
        s.cov = a[4 * m * m:].reshape(-1, m)


def formula(D, M, ridge=1e-3):
    """the formula in the changes of a dump, the share that the state's own numbers can do taken out by overlaps, and the overlap that is left"""
    x = np.array([float(n[0] != '3' and all(k[0] == '3' for k in d)) for n, d in M])
    two = np.nonzero(x == 0)[0]
    s = 1 / np.sqrt(np.maximum(np.diag(D.S)[two], 1e-300))
    A = D.S[np.ix_(two, two)] * np.outer(s, s) + ridge * np.eye(len(two))
    before = x @ D.S @ x
    x[two] = -s * np.linalg.solve(A, s * (D.S @ x)[two])
    return x, x @ D.S @ x / before


def build(dump, file, state, out, ridge=1e-3):
    """state with the formula"""
    D, M = Dump(dump), read_modes(file)
    assert [n for n, _ in M] == D.names, 'modes and dump differ'
    x, left = formula(D, M, ridge)
    P = numbers(state)
    for (_, d), a in zip(M, x):
        for k, v in d.items():
            P[k] = P.get(k, 0.) + a * v
    open(out, 'w').writelines('%s %.12g\n' % kv for kv in P.items())
    slope = 2 * D.cov @ x
    return left, slope.mean(), slope.std(ddof=1) / len(slope) ** .5, x @ D.K @ x


if __name__ == '__main__':
    a = sys.argv[2:]
    if sys.argv[1] == 'modes':
        w = {k: v if k == 'use' else float(v) for k, v in (x.split('=') for x in a[7:])}
        w['all_numbers'] = w.pop('all', 0) > 0
        print('the numbers hold %.3f of the amplitude, %d stars' % modes(a[0], int(a[1]), int(a[2]), float(a[3]), a[4], float(a[5]), a[6], **w))
    else:
        left, slope, error, curvature = build(*a[:4], *map(float, a[4:5]))
        print('overlap left %.2f, forecast for the whole cell: slope %.6f(%.6f) + curvature %.6f = %.6f Ha' % (left, slope, error, curvature, slope + curvature))
