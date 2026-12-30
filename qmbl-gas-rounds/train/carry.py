"""python carry.py SOURCE.npz INSTANCE.json OUT.npz [--walkers 1024] [--liquid [--fresh] [--lifts]]: a trained state as the start for another size, density or spin, a liquid from a crystal too.
The numbers of the sums stay (those in U grow like sqrt(rs)). The pair function is one function of the wave number, T(k) in U = sum_k T(k) |rho_k|^2 / n, the same in every cell and going
to the zero-point motion of the plasma at small k; the radial functions and the density waves of the new cell are fitted to it. With --fresh a liquid starts from theory alone: nothing trained, no fitted number.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import argparse

from scipy.interpolate import PchipInterpolator
from scipy.special import j0

from train import *
from start import *
from parquet import Liquid
from second import numbers, rule


def refit(f, r, w, rc, K):
    """coefficients of the radial functions of a cell with range rc for the values f at distances r, weights w; smooth where nothing is known"""
    B = np.asarray(radial(jnp.asarray(r), rc, K)) * np.sqrt(w)[:, None]
    d = np.diff(np.eye(K), 3, axis=0)
    return np.linalg.solve(B.T @ B + 1e-6 * np.trace(B.T @ B) / K * (d.T @ d + 1e-3 * np.eye(K)), B.T @ (f * np.sqrt(w)))


def transform(c, K, k):
    """T(k) of each of the K radial functions of a cell"""
    r = (np.arange(6000) + 0.5) * c.rc / 6000
    f = np.asarray(radial(jnp.asarray(r), c.rc, K))
    x = r[:, None] * k
    w = 4 * np.pi * r[:, None] ** 2 * np.sinc(x / np.pi) if c.dim == 3 else 2 * np.pi * r[:, None] * j0(x)
    return (w.T @ f) * c.rc / 6000 / (4 * np.pi / 3 if c.dim == 3 else np.pi)


def no_cliff(u):
    """radial functions u[kind] of a later round without a cliff at short distance. Electrons of a crystal never come closer than about 0.9 there, so the first number (the function around r = 0,
    felt below 1) has no weight in training and can run away: -310 at 69 electrons, rs 75, -7,610 at 113. A walker with a pair closer than 0.8 then sits on a slope where the local energy is
    1e4 to 1e6 too low and hardly gets away; random starts lose 500 moves there. A number that has run away is put on the straight line through the next two, all others stay"""
    u = np.array(u, float)
    u[:, 0] = np.where(abs(u[:, 0]) > 3 * abs(u[:, 1]) + 3, 2 * u[:, 1] - u[:, 2], u[:, 0])
    return u


def plasma(c, k):
    """T(k) / sqrt(rs) of long waves: log psi = -|rho_k|^2 / (2 n S), S = k^2 / (2 w rs^2) with w^2 = 3 / rs^3, or 2 k / rs^3 in two dimensions"""
    return -(3**0.5) / k**2 if c.dim == 3 else -(2**0.5) * k**-1.5


def pairs(c0, u0, w0, c1, K1, shells, most=10.0):
    """radial functions u and density waves c of the cell c1 from those of c0, all over sqrt(rs)"""
    k0, k1 = (np.sqrt(c.shells[c.shells < most**2]) for c in (c0, c1))
    T0 = transform(c0, len(u0), k0) @ u0
    T0[: len(w0)] += w0
    law = PchipInterpolator(np.concatenate([[0.0], k0]), np.concatenate([[1.0], T0 / plasma(c0, k0)]), extrapolate=True)
    return split_waves(c1, law(np.minimum(k1, k0[-1])) * plasma(c1, k1), k1, K1, shells)


def split_waves(c1, T1, k1, K1, shells):
    """radial functions and density waves whose T(k) is T1 at the wave numbers k1"""
    A = np.concatenate([transform(c1, K1, k1), np.eye(len(k1), shells)], 1)
    many = np.array([(abs(c1.k2 - v * v) < 1e-6).sum() for v in k1])
    S = np.minimum(1, k1**2 / 8 if c1.dim == 3 else k1**1.5 / 6)  # about the structure factor: long waves have small amplitudes
    W = np.sqrt(many) * S
    d = np.concatenate([np.diff(np.eye(K1), 3, axis=0), np.zeros((K1 - 3, shells))], 1)
    o = np.linalg.solve(A.T @ (A * W[:, None] ** 2) + 1e-4 * d.T @ d + 1e-9 * np.eye(K1 + shells), A.T @ (T1 * W**2))
    return o[:K1], o[K1:], np.abs((A @ o - T1) * W).max()


def close(c, u, rs, ups, downs, inner=0.9, outer=1.5):
    """radial functions u[kind] of a liquid whose source, a crystal, never saw electrons closer than about 1: from `outer` on they stay, further in they follow the pair functions of
    parquet.py, shifted to fit"""
    q, r = Liquid(c.dim, rs, ups, downs), np.linspace(0.02, c.rc, 400)
    B, s, out = np.asarray(radial(jnp.asarray(r), c.rc, u.shape[1])), np.clip((r - inner) / (outer - inner), 0, 1), []
    s = s * s * (3 - 2 * s)
    m = abs(r - (inner + outer) / 2) < 0.1
    for k, v in enumerate(u):
        con = np.asarray(contact(jnp.asarray(r), c.rc, rs, c.dim, jnp.full(len(r), k == 0)))
        old, new = B @ v + con, q.u(r, k == 0)
        out.append(refit(s * old + (1 - s) * (new + (old - new)[m].mean()) - con, r, np.ones(len(r)), c.rc, u.shape[1]))
    return np.array(out)


def theory(c, rs, ups, downs, K, shells):
    """pair functions u[kind] and density waves c of a liquid from theory alone (parquet.py); the misfit is the energy lost by the limited form, in uHa per electron"""
    q = Liquid(c.dim, rs, ups, downs)
    law = PchipInterpolator(np.append(0, q.k), np.append(1, q.T / (plasma(c, q.k) * rs**0.5)))
    k0, dk = np.sqrt(c.shells[c.shells < 100]), 0.1
    k1 = k0[-1] + (np.arange(int(40 / dk)) + 0.5) * dk  # beyond the shells one by one: as if continuous
    k = np.concatenate([k0, k1])
    many = np.array([(abs(c.k2 - v * v) < 1e-6).sum() for v in k0])
    volume = c.n * (4 * np.pi / 3 if c.dim == 3 else np.pi)
    many = np.concatenate([many, volume / (4 * np.pi**2) * k1**2 * dk if c.dim == 3 else volume / (4 * np.pi) * k1 * dk])  # one of each pair k, -k
    r = (np.arange(12000) + 0.5) * c.rc / 12000
    con = [np.asarray(contact(jnp.asarray(r), c.rc, rs, c.dim, jnp.full(len(r), same))) for same in (True, False)]
    x = r[:, None] * k
    shell = (4 * np.pi * r[:, None] ** 2 * np.sinc(x / np.pi) / (4 * np.pi / 3) if c.dim == 3 else 2 * r[:, None] * j0(x)) * c.rc / 12000
    f = np.asarray(radial(jnp.asarray(r), c.rc, K))
    A = np.concatenate([shell.T @ f, np.eye(len(k), shells)], 1)
    left = law(np.minimum(k, q.k[-1])) * plasma(c, k) * rs**0.5 - con[1] @ shell
    W = np.sqrt(many * k**2 * np.interp(k, q.k, q.S))
    M = A * W[:, None]
    d = np.concatenate([np.diff(np.eye(K), 3, axis=0), np.zeros((K - 3, shells))], 1)
    o = np.linalg.solve(M.T @ M + 1e-7 * np.trace(M.T @ M) / K * d.T @ d, M.T @ (left * W))
    off = ((M @ o - left * W) ** 2).sum() * 2 / c.n / rs**2 * 1e6
    s = slice(None, None, 30)
    like = refit(f[s] @ o[:K] + np.interp(r[s], q.r, q.extra) + (con[1] - con[0])[s], r[s], np.ones(len(r[s])), c.rc, K)
    return np.array([like, o[:K]] if downs else [like]), o[K:], off


def restar(p, stars, wide):
    """the terms with the lattice as each electron sees it, for another number of stars of its waves; the last star (the waves of the charge) is the same in both"""
    G, old, out = p['e0'].size, p['q0'].size, seen(p, stars, wide)
    new, k = out['q0'].size, min(old, out['q0'].size)
    i, j = np.triu_indices(old)
    at = lambda i: i + new - old
    for r in range(len(p['top'])) if k else ():
        M = np.zeros((new, new))
        ok = at(i) >= 0
        M[at(i[ok]), at(j[ok])] = p[f'N{r}'][ok]
        out[f'N{r}'] = M[np.triu_indices(new)]
        for name in 'qJx':
            out[f'{name}{r}'][-k:] = p[f'{name}{r}'][-k:]
        out[f'O{r}'][-k:] = p[f'O{r}'][-k:]
        out[f'Y{r}'][:, -k:] = p[f'Y{r}'][:, -k:]
        out[f'X{r}'][-k:, :G], out[f'X{r}'][-k:, -k:] = p[f'X{r}'][-k:, :G], p[f'X{r}'][-k:, -k:]
    return out


def two_kinds(p, like=0.5):
    """the same state with numbers of their own for partners of equal and of opposite spin; `like`: share of the partners with equal spin"""
    p, out = complete(p), {}
    assert len(p['u0']) == 1
    for k, v in p.items():
        a = k.rstrip('0123456789')
        if a == 'u' and k != a:
            v = np.tile(v, (2, 1))
        elif a in ('H', 'V', 'W') and k != a:  # sum_{l <= m} v_lm s_l s_m with s = s1 + s2
            G = p['B' + k[1:]].shape[0 if a == 'W' else 1]
            i, j = np.triu_indices(G)
            M = np.zeros((2 * G, 2 * G))
            for x, y in ((0, 0), (0, G), (G, 0), (G, G)):
                np.add.at(M, (np.minimum(i + x, j + y), np.maximum(i + x, j + y)), v)
            v = M[np.triu_indices(2 * G)]
        elif a == 'e' and k != a:
            v = np.tile(v, 2)
        elif a in ('E', 'B', 'C', 'A', 'L') and k != a:
            v = np.tile(v, (2, 2))
        elif a == 'O' and k != a:
            v = np.tile(v, (1, 2))
        elif a == 'Y' and k != a:
            v = np.tile(v, (2, 1))
        elif a == 'X' and k != a:
            G = v.shape[1] - v.shape[0]
            v = np.concatenate([v[:, :G], v], 1)
        elif a == 'h' and k != a:
            v = np.concatenate([like * v, (1 - like) * v])
        elif a == 'D' and k != a and not len(v):  # no rows: only the size changes
            v = np.zeros((0, sum(p[b + k[1:]].size * (2 if b == 'e' else 4) for b in 'eEBCAL')))
        elif a == 'D' and k != a:  # every row holds e, E, B, C, A, L
            shapes = [p[b + k[1:]].shape for b in 'eEBCAL']
            parts = np.split(v, np.cumsum([np.prod(b, dtype=int) for b in shapes])[:-1], 1)
            v = np.concatenate([np.tile(b.reshape(len(v), *c), (1, *(2,) * len(c))).reshape(len(v), -1) for b, c in zip(parts, shapes)], 1)
        out[k] = v
    return out


def without_order(p):
    """a liquid from a crystal whose moves depend on the order: they take the numbers that belong to no order at all"""
    p = dict(complete(p))
    for r in range(len(p['top'])):
        rows, y = p[f'D{r}'], -p['mid'][r, 0] / p['mid'][r, 1]
        add = sum((y ** (j + 1) * v for j, v in enumerate(rows)), np.zeros(rows.shape[1]))
        for k in 'eEBCAL':
            m = p[f'{k}{r}'].size
            p[f'{k}{r}'], add = p[f'{k}{r}'] + add[:m].reshape(p[f'{k}{r}'].shape), add[m:]
    return {**p, **switched(p, 0)}


def second_order(P, dim0, rs0, ups0, downs0, dim1, rs1, ups1, downs1):
    """the second-order numbers for another density or spin: they follow the rule of second.py for the new system over that for the old one (at the wave number 1.5, where they matter most). Pairs that
    the source doesn't have start from the rule, with S = -sum W"""
    size = lambda *a: np.exp(-((1.5 * np.array([0.7, 1.1, 1.7])) ** 2) / 2) * np.array([0.7, 1.1, 1.7]) ** a[0] @ rule(*a)
    out = P * size(dim1, rs1, ups1, downs1) / size(dim0, rs0, ups0, downs0)
    new = rule(dim1, rs1, ups1, downs1)
    if dim0 != dim1:
        return numbers(new, new * (downs1 > 0))
    if downs1 and not downs0:
        out[1] = numbers(new, new)[1]
    return out if downs1 else out * np.array([1.0, 0.0])[:, None, None]


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('source')
    ap.add_argument('instance')
    ap.add_argument('out')
    ap.add_argument('--walkers', type=int, default=1024)
    ap.add_argument('--moves', type=int, default=120)
    ap.add_argument('--kinds', type=int, default=0, help='2: numbers of their own for partners of opposite spin')
    ap.add_argument('--liquid', action='store_true', help='plane waves also where a crystal is known')
    ap.add_argument('--fresh', action='store_true', help='a liquid with nothing from the source but the form: pair functions from theory alone (parquet.py), no moves')
    ap.add_argument('--shells', type=int, default=0, help='of density waves; as many as the source has when 0')
    ap.add_argument('--lifts', action='store_true', help='a liquid with both spins gets the law of the lifts, zero where the source has none')
    ap.add_argument('--seen', type=int, default=-1, help='stars for the terms with the lattice as each electron sees it; as in the source when -1')
    ap.add_argument('--wide', type=float, default=0.0, help='where their windows end')
    a = ap.parse_args()
    s, i0, p0 = load(a.source)
    p0 = complete(p0)
    crystal = 'lattice' in p0
    if a.kinds == 2 and len(p0['u0']) == 1:
        q = json.load(open(a.instance))['params']
        p0 = two_kinds(p0, (int(q['N_up']) ** 2 + int(q['N_dn']) ** 2) / (int(q['N_up']) + int(q['N_dn'])) ** 2)
    i1 = json.load(open(a.instance))
    (n0, rs0), (n1, rs1) = ((int(i['params']['N_up']) + int(i['params']['N_dn']), float(i['params']['rs'])) for i in (i0, i1))
    c0, c1 = Cell(i0['lattice'], n0), Cell(i1['lattice'], n1)
    K0, K1 = p0['u0'].shape[1], int(np.ceil(c1.rc / STEP)) + 1
    sh0, sh1 = len(p0['c']), a.shells or len(p0['c'])
    liquid = a.liquid or i1['lattice'] not in ('bcc', 'triangular', 'square')
    lattice, site, down, extra, P1 = (None,) * 5 if liquid else lattice_of(i1)
    ups, downs = int(i1['params']['N_up']), int(i1['params']['N_dn'])
    g0, g1 = np.sqrt(rs0), np.sqrt(rs1)
    r = np.linspace(0.02, c1.rc, 400)
    w = np.where(r < 0.5, 1e-4, np.where(r < 1.2, 0.3, 1.0))
    rounds, kinds = len(p0['top']), len(p0['u0'])
    value = lambda u: np.asarray(radial(jnp.asarray(r), c0.rc, K0)) @ u
    if crystal:
        p0 = {**p0, **{f'u{q}': no_cliff(p0[f'u{q}']) for q in range(1, rounds)}}
    if liquid and crystal:
        p0 = without_order(p0)
    p = {k: v for k, v in p0.items() if k not in ('order', 'star', 'f', 'm', 'lattice', 'down', 'ramp')}
    u0 = [pairs(c0, u / g0, p0['c'] / g0, c1, K1, sh1) for u in p0['u0']]
    p['u0'], p['c'] = g1 * np.array([u for u, _, _ in u0]), g1 * np.mean([c for _, c, _ in u0], 0)
    if liquid and crystal:
        p['u0'] = close(c1, p['u0'], rs1, ups, downs)
    for q in range(1, rounds):
        p[f'u{q}'] = g1 / g0 * np.array([refit(value(u), r, w, c1.rc, K1) for u in p0[f'u{q}']])
    for q in range(rounds):
        for k in 'HVWJNO':
            p[f'{k}{q}'] = p0[f'{k}{q}'] * g1 / g0
    p['b'] = np.interp(np.sqrt(c1.shells[:sh1]), np.sqrt(c0.shells[:sh0]), p0['b'])
    p['reach'], p['span'] = np.minimum(p0.get('reach', c0.rc), c1.rc), np.minimum(p0['span'], c1.rc)
    if a.fresh:
        assert liquid
        p['u0'], p['c'], off = theory(c1, rs1, ups, downs, K1, sh1)
        u0 = [(0, 0, off)]
        for k in p:
            if k == 'b' or (k[-1].isdigit() and k != 'u0' and k[:-1] in ('u', 'e', 'E', 'B', 'C', 'A', 'L', 'H', 'V', 'W', 'h')):
                p[k] = np.zeros_like(p[k])
    if p0['P2'].size:  # the second-order terms: the numbers of a crystal say nothing about a liquid, and there is nothing to gain in a crystal
        i = i0['params']
        q = rule(c1.dim, rs1, ups, downs)
        p['P2'] = second_order(p0['P2'], c0.dim, rs0, int(i['N_up']), int(i['N_dn']), c1.dim, rs1, ups, downs) if liquid != crystal and not a.fresh else numbers(q, q * (downs > 0))
        p['far'] = np.minimum(p0.get('far', c0.rc), c1.rc)  # the end of the functions stays, so that the numbers keep their meaning
    rng = np.random.default_rng(0)
    if liquid:
        waves = [orbitals(c1, m) for m in (ups, downs) if m]
        most = max(map(len, waves))  # both spins in one array
        p['wave'] = np.stack([np.concatenate([v, np.zeros((most - len(v), *v.shape[1:]))]) for v in waves])
        x = rng.random((a.walkers, n1, c1.dim)).reshape(a.walkers, -1) * np.tile(c1.box, n1) * rs1
        p |= seen(p, 0)
        p['cq'] = p0['cq'] * g1 / g0 if p0['cq'].size and downs else np.zeros((len(LIFT_B) if a.lifts and downs else 0, len(LIFT_S)))
    else:
        p['wave'] = np.stack([orbitals(c1, len(X) + (0 if extra is None else len(extra[i])), lattice, X[0], None if extra is None else extra[i]) for i, X in enumerate(site)])
        p |= dict(lattice=lattice, down=down)
        p['f'], p['m'] = p0['f'] * g1 / g0, p0['m']  # functions of the order of the charge, and of the spins if there are both
        p['order'], p['star'] = waves_of(p)
        more = int(p['star'].max()) + 1 - p['f'].shape[1]
        if more > 0:
            p['f'], p['m'] = (np.concatenate([np.zeros((len(v), more, 3)), v], 1) for v in (p['f'], p['m']))
        elif more < 0:
            p['f'], p['m'] = p['f'][:, -more:], p['m'][:, -more:]
        p['cq'] = np.zeros((0, len(LIFT_S)))
        stars = (a.seen if a.seen >= 0 else min(p0['q0'].size // WINDOWS + max(more, 0), p['f'].shape[1])) if p0['q0'].size or a.seen > 0 else 0
        p |= restar(p, stars, a.wide or min(float(p0['wide']) if p0['q0'].size else float(p['reach']), c1.rc))
        x = (places(c1, site.reshape(-1, c1.dim), n1, a.walkers, rng) + rng.normal(size=(a.walkers, n1, c1.dim)) * 0.8 / rs1**0.25).reshape(a.walkers, -1) * rs1
    eng, tau = Engine(i1, p, 'double'), 0.05 * rs1**1.5 / n1 ** (1 / 3)
    for i in range(2 * n1 // 10 if liquid else 0):  # from random places: plain moves first, those along the drift can end in a trap right next to a zero of psi
        x, _, ac = eng.sample(p, x, tau / 6, 10, 1000 + i, drift=0)
        tau *= np.exp(1.5 * (ac - 0.5))
    for i in range(a.moves // 10):
        x, _, ac = eng.sample(p, x, tau, 10, i)
        tau *= np.exp(1.5 * (ac - 0.6))
        if a.fresh and i == 4:  # the means of the sums, which have no weight yet
            p |= {f'h{q}': m[: p['e0'].size] for q, m in enumerate(eng.means(p, x)[0])}
            eng = Engine(i1, p, 'double')
        if p['q0'].size and i == 4 and (p['q0'] == 0).any():  # means of the sums over the lattice that the source doesn't have; their coefficients are zero
            mean = eng.means(p, x)[0][:, p['e0'].size :]
            p |= {f'q{q}': np.where(p[f'q{q}'] == 0, mean[q], p[f'q{q}']) for q in range(rounds)}
            eng = Engine(i1, p, 'double')
    e = eng.energy(p, x)[0] / n1 * 1e6
    np.savez(a.out, instance=json.dumps(i1), **({} if liquid else {'site': site}), x=x, tau=tau, **{'p_' + k: np.asarray(b) for k, b in p.items()})
    if not liquid:
        if site.size // c1.dim < n1:
            import crystal as cr

            M, Z, _ = cr.crowded(n1, site[0])
            print('harmonic crystal of %d sites with the other electrons between them %.1f uHa per electron (M %.6f, Z %.4f)' % (len(site[0]), 1e6 * (M / rs1 + Z / rs1**1.5), M, Z))
        else:
            D = np.linalg.eigvalsh(dynamical(P1, lattice_waves(c1, P1)))
            print('harmonic crystal %.1f uHa per electron' % (1e6 * (madelung(P1) / rs1 + np.sqrt(np.clip(D, 0, None)).sum() / 2 / len(D) / rs1**1.5)))
    print('%d numbers; sampled %.1f +- %.1f, median %.1f, spread %.1f, acceptance %.2f; misfit of the pair function %.4f' % (eng.size, e.mean(), e.std() / len(e) ** 0.5, np.median(e), e.std(), ac, max(v[2] for v in u0)))
