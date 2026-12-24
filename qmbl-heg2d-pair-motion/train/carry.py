"""carry.py SRC.npz OUT.npz N2 NUP2 RS2 : a trained state of one cell as the start for another.  SRC: params.npz of an entry (58 electrons; give RS1 in env) or a training file.
Radial functions keep their shape in units of rs (their cut at half the cell moves, so their weights are fitted again); plane-wave terms carry the total pair function and
total backflow at every wavelength; what enters the exponent grows like sqrt(rs), the contact term is exact."""

import os, sys
from vmc import *
from state import LAW_B, LAW_S

src, out, N2, U2, rs2 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
s = dict(np.load(src, allow_pickle=True))
own = 'cfg' in s
kw = (
    json.loads(str(s['cfg']))
    if own
    else dict(layers=3, K=10, npw=6, rs=float(os.environ['RS1']), nup=int(os.environ.get('NUP1', 29)), ndn=int(os.environ.get('NDN1', 29)))
)
p = (
    (
        {k[2:]: np.asarray(v) for k, v in s.items() if k.startswith('p_')}
        if 'keys' not in s or os.environ.get('LAST')
        else unflat(s['avg'], {k[2:]: np.asarray(v) for k, v in s.items() if k.startswith('p_')}, [str(k) for k in s['keys']])
    )
    if own
    else {k: np.asarray(v) for k, v in s.items()}
)
c1 = make_cfg(**kw)
kw2 = {**kw, 'rs': rs2, 'nup': U2, 'ndn': N2 - U2}
c2 = make_cfg(**kw2)
g = np.sqrt(rs2 / c1.rs)
r = np.linspace(0.01, max(c1.L, c2.L) / 2 - 1e-3, 1200)
dr = r[1] - r[0]


def basis(c):
    ok = r < c.L / 2
    B = np.zeros((len(r), c.K))
    B[ok] = np.asarray(radial0(jnp.asarray(r[ok] ** 2), c.L / 2, c.K))
    return B


B1, B2 = basis(c1), basis(c2)
cut = lambda c: np.maximum(1 - (r / (c.L / 2)) ** 2, 0) ** 3
cusp = lambda c, sp, ga: -ga * c.rs * cuspF(c.rs)[sp] * np.exp(-r / cuspF(c.rs)[sp]) * cut(c)


def fit(t, w, first, ridge=2e-3):
    Bw = B2 * w[:, None]
    M = Bw.T @ Bw
    return first + np.linalg.solve(M + ridge * np.trace(M) / c2.K * np.eye(c2.K), Bw.T @ (t * w - Bw @ first))  # near the weights of the source


inside = np.where(r < c2.L / 2, 1.0, 0.0) * np.sqrt(r) * np.clip(r / 0.8, 0, 1)  # where electrons are
q = {k: v.copy() for k, v in p.items()}
from scipy.special import j0

shell = lambda c: np.sort(np.unique(np.round(np.linalg.norm(shells(c.L, c.npw)[0], axis=1), 9)))
k1, k2 = shell(c1), shell(c2)
FT = lambda f, k: 2 * np.pi * (j0(np.outer(k, r)) * f * r).sum(1) * dr
old = [g * (cusp(c1, sp, ga) + B1 @ p['u'][sp]) for sp, ga in ((0, 1 / 3), (1, 1.0))]
for sp, ga in ((0, 1 / 3), (1, 1.0)):
    t = old[sp] - cusp(c2, sp, ga)
    q['u'][sp] = fit(t, inside, g * p['u'][sp], 1e-4)
    print(
        'pair function, rms error of the fit',
        np.sqrt(np.mean(((B2 @ q['u'][sp] - t) * (r > 0.8) * (r < 0.8 * c2.L / 2)) ** 2)).round(4),
        abs(q['u'][sp]).max().round(2),
    )
one = U2 == N2
mean = lambda f: f[0] if one else (f[0] + f[1]) / 2
# U: total pair function = radial + (2/n) sum_half pw cos -> its transform at a wave is radial(k) + pi pw(k)
new = [cusp(c2, sp, ga) + B2 @ q['u'][sp] for sp, ga in ((0, 1 / 3), (1, 1.0))]
between = lambda f, power: np.interp(k2, k1, f * k1**power) / k2**power * np.where(k2 > k1[-1] * 1.05, 0, 1)
if len(p['pw']):
    # waves of the density; with all spins alike those of the spin density are the same thing
    waves = lambda a, b: p[a] + p[b] if one and b in p else p[a]
    q['pw'] = g * between(waves('pw', 'sw'), 1.5) + (FT(mean(old), k2) - FT(mean(new), k2)) / np.pi
if 0 < U2 < N2:  # the same for the spin density: half the difference between like and unlike spins
    odd = lambda f: (f[0] - f[1]) / 2
    q['sw'] = g * between(p.get('sw', np.zeros(c1.npw)), 1.5) + (FT(odd(old), k2) - FT(odd(new), k2)) / np.pi
for l in range(c1.layers):
    if l:
        q[f'u{l}'] = np.stack([fit(g * (B1 @ p[f'u{l}'][sp]), inside, g * p[f'u{l}'][sp]) for sp in (0, 1)])
    q[f'uh{l}'] = g * p[f'uh{l}']
    for w in ('ws', 'wv', 'wt'):
        q[f'{w}{l}'] = np.stack(
            [
                np.stack(
                    [fit(B1 @ p[f'{w}{l}'][sp, :, a], inside * r ** (dict(ws=0, wv=1, wt=2)[w]), p[f'{w}{l}'][sp, :, a]) for a in range(p[f'{w}{l}'].shape[2])],
                    1,
                )
                for sp in (0, 1)
            ]
        )
    e = [B1 @ p[f'eta{l}'][sp] for sp in (0, 1)]
    q[f'eta{l}'] = np.stack([fit(v, inside * r, p[f'eta{l}'][sp]) for sp, v in enumerate(e)])
    if l == 0:  # Y' = eta r, Y(k) = radial - (pi/2) pwb
        Y = lambda f: -np.cumsum((f * r)[::-1])[::-1] * dr
        q['pwb'] = between(waves('pwb', 'swb'), 1.0) - (FT(Y(mean(e)), k2) - FT(Y(mean([B2 @ q['eta0'][sp] for sp in (0, 1)])), k2)) * 2 / np.pi
        if 'sw' in q:
            q['swb'] = between(p.get('swb', np.zeros(c1.npw)), 1.0) - (FT(Y(odd(e)), k2) - FT(Y(odd([B2 @ q['eta0'][sp] for sp in (0, 1)])), k2)) * 2 / np.pi
own_pair = [k for k in ('f0', 'f2', 'e0', 'e2', 'cl', 'cq') if k in p and not one]  # terms of opposite spins
if one:
    q = {k: v for k, v in q.items() if k not in ('f0', 'f2', 'e0', 'e2', 'cl', 'cq', 'sw', 'swb')}
    q.setdefault('gd', np.array([20.0, 1.0]))  # see crowding in state.py: without it 1 random start in 1,000 stays trapped at 21 electrons, rs 20

for k in own_pair:
    if k not in ('cl', 'cq'):
        q[k] = fit(B1 @ p[k], inside, p[k])  # the pair terms next to the determinants keep their size


def lift_law(p, c):
    """the lifts of a trained state as the 12 numbers of state.law: hardly any of them depends on size or density"""
    if 'cl' not in p:
        return p['cq']
    t, u = lift_table(c.nup, c.n - c.nup, len(p['cl'])), (2 * np.pi / c.L) ** 2
    D, q2 = t['lab'][:, 0] * u, t['lab'][:, 1] * u
    A = np.stack([np.exp(-b * D - s * q2) for b in LAW_B for s in LAW_S], 1)
    y = p['cl'] * np.pi * c.n + (A @ p['cq'].ravel() if 'cq' in p else 0)
    w = np.sqrt(np.bincount(t['c'], minlength=len(D)) * D)[:, None]
    H = (A * w).T @ (A * w)
    return np.linalg.solve(H + 1e-3 * np.trace(H) / len(H) * np.eye(len(H)), (A * w).T @ (y * w[:, 0])).reshape(len(LAW_B), len(LAW_S))


# lifts here: with LAW=1 all of them by the law, and a list of LIFTS classes (default 200) for what the law misses, which starts at zero.
# Without it the list alone; LIFTS=0: up to lift energy 7.8 (hbar^2/2m)/rs^2, at most 200 classes
COUNT = int(os.environ.get('LIFTS', 0))
if 'cl' in own_pair or 'cq' in own_pair:
    cq = lift_law(p, c1)
    print('law of the lifts (times exp(-b D), columns exp(-s q^2)):', np.round(cq, 2).tolist())
    q.pop('cq', None)
    if int(os.environ.get('LAW', 'cq' in p)):
        q['cq'], q['cl'] = cq.copy(), np.zeros(COUNT or 200)
        own_pair = [k for k in own_pair if k not in ('cl', 'cq')] + ['cl', 'cq']
    elif (c1.n, c1.nup) == (c2.n, c2.nup) and COUNT in (0, len(p.get('cl', []))) and 'cq' not in p:
        q['cl'] = p['cl'].copy()
    else:
        u2 = (2 * np.pi / c2.L) ** 2
        if not COUNT:
            COUNT = 200
            while True:
                try:
                    lab2 = lift_table(c2.nup, c2.n - c2.nup, COUNT)['lab']
                    break
                except AssertionError:
                    COUNT -= 10
            COUNT = int((lab2[:, 0] * u2 <= 7.8).sum())
        lab2 = lift_table(c2.nup, c2.n - c2.nup, COUNT)['lab']
        q['cl'] = sum(cq[i, j] * np.exp(-b * lab2[:, 0] * u2 - s_ * lab2[:, 1] * u2) for i, b in enumerate(LAW_B) for j, s_ in enumerate(LAW_S)) / (
            np.pi * c2.n
        )
        print('lifts: %d classes up to energy %.2f' % (COUNT, lab2[-1, 0] * u2))
if own_pair:
    # The state is 1 + sum over pairs. Only the sum's changes relative to 1 + its mean matter, and the mean grows with the number of pairs,
    # so the weights are scaled to keep these relative changes per pair as they were.
    m1 = Model(c1)
    pj = {k: jnp.asarray(v) for k, v in p.items()}
    off = {**pj, **{k: 0 * pj[k] for k in own_pair if k in pj}}
    both = jax.jit(jax.vmap(lambda x: (m1.logpsi(pj, x), m1.logpsi(off, x))))
    (s1, a1), (s2, a2) = both(jnp.asarray(s['x'][:512]))
    m = float(np.median(np.asarray(s1 * s2 * jnp.exp(a1 - a2)))) - 1
    per = lambda c: c.nup * (c.n - c.nup) / c.n  # up-down pairs within a given distance
    m2 = m * per(c2) / per(c1)
    scale = 1 / (1 + m) / (1 - m2 / (1 + m))
    for k in own_pair:
        q[k] = q[k] * scale
    print('sum over pairs: mean %.3f in the source, %.3f expected here before scaling; weights scaled by %.3f' % (m, m2, scale))
print('pw', p['pw'].round(2), '->', q['pw'].round(2))
print('pwb', p['pwb'].round(3), '->', q['pwb'].round(3))
if 'sw' in q:
    print('waves of the spin density', q['sw'].round(2), 'and in the backflow', q['swb'].round(3))
print(
    'largest weights',
    {k: float(abs(q[k]).max().round(1)) for k in q if abs(q[k]).max() > 4},
    'before',
    {k: float(abs(p[k]).max().round(1)) for k in p if abs(p[k]).max() > 4},
)
same = 'x' in s and (c1.n, c1.nup) == (c2.n, c2.nup)
x = np.asarray(s['x']) * (c2.L * c2.rs / (c1.L * c1.rs)) if same else start_walkers(c2, 4096, 1)  # the same cell at another density: its walkers, stretched
np.savez(out, cfg=json.dumps(kw2), x=x, **{'p_' + k: v for k, v in q.items()})
print('walkers', 'stretched from the source' if same else 'on a jittered grid')
