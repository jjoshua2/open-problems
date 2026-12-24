"""python two_collisions.py STATE.npz[@avg] WALKERS : would two collisions at once lower the energy?
The state holds the lifts T of opposite-spin pairs to first order, as 1 + T + ... in front of the determinants. The next order is x2 = T^2 / 2 with all
exchanges. This scores f = x2 / (1 + T + ...) as one more direction on the state's own samples: gain = F^2 / D, with the force F = -cov(f, local energy)
and the curvature D = <(change of f in one move)^2> / (2 x its time). First as it is, then after the state's own pair numbers have taken their share of f."""

import multiprocessing

from shared import *
from state import LAW_B, LAW_S, LAW_TOP

OWN = ('cl', 'cq', 'f0', 'f2', 'e0', 'e2', 'u', 'pw', 'sw', 'uh', 'eta')


def members(p, c):
    """all lifts (k, l -> K, L) with their amplitudes t, by pairs (k, l): T = sum of t R_up[K, k] R_dn[L, l], with R[K, k] the determinant with wave k
    replaced by K over the determinant. Waves are integers, units of 2 pi / L"""
    u, sq = 4 * np.pi / c.n, lambda v: (v**2).sum(-1)
    w = np.stack(np.meshgrid(*[np.arange(-14, 15)] * 2, indexing='ij'), -1).reshape(-1, 2)
    w = w[np.argsort(sq(w), kind='stable')]
    nu, nd = c.nup, c.n - c.nup
    up, dn, top, rows = w[:nu], w[:nd], int(LAW_TOP * c.n / (4 * np.pi)), []
    t = lift_table(nu, nd, len(p['cl']))
    lab = {tuple(v): i for i, v in enumerate(t['lab'].astype(int))}
    for a, k in enumerate(up):
        for b, l in enumerate(dn):
            K = w[nu:]
            L = k + l - K
            K, L = K[sq(L) > sq(dn[-1])], L[sq(L) > sq(dn[-1])]
            d, e, q2 = sq(K) - sq(k), sq(L) - sq(l), sq(K - k)
            amp = np.zeros(len(K))
            if 'cq' in p:
                near = (d <= top) & (e <= top)
                law = (np.exp(-u * np.outer(d + e, LAW_B)) @ p['cq'] * np.exp(-u * np.outer(q2, LAW_S))).sum(1)
                amp += near * law / (np.pi * c.n)
            for j in np.where(d + e <= t['lab'][-1, 0])[0]:
                x, y = (sq(k), sq(K[j])), (sq(l), sq(L[j]))
                if nu == nd and y < x:
                    x, y = y, x
                i = lab.get(tuple(map(int, (d[j] + e[j], q2[j], *x, *y))))
                amp[j] += p['cl'][i] if i is not None else 0
            i = abs(amp) > 1e-9
            rows.append((a, b, K[i], L[i], amp[i]))
    Ks, Ls = (np.unique(np.concatenate([r[i] for r in rows]), axis=0) for i in (2, 3))
    place = [{tuple(v): i for i, v in enumerate(q)} for q in (Ks, Ls)]
    find = lambda s, v: np.array([place[s][tuple(q)] for q in v], int)
    return up, dn, Ks, Ls, [(a, b, find(0, K), find(1, L), t) for a, b, K, L, t in rows]


def second(X):
    """T and x2 for the determinants of the moved coordinates X (electrons, 2)"""
    c, (up, dn, Ks, Ls, rows) = JOB
    g, nu, nd = 2j * np.pi / c.L, len(up), len(dn)
    R = [np.exp(g * (K @ y.T)) @ np.linalg.inv(np.exp(g * (k @ y.T))) for y, k, K in ((X[:nu], up, Ks), (X[nu:], dn, Ls))]
    Z = np.empty((nu, nd, nu, nd), complex)
    for a, b, i, j, t in rows:
        Z[a, b] = (R[0][i] * t[:, None]).T @ R[1][j]
    T, Mu, Md = np.einsum('abab->', Z), np.einsum('abcb->ac', Z), np.einsum('abad->bd', Z)
    return T.real, 0.5 * (T * T - (Mu * Mu.T).sum() - (Md * Md.T).sum() + np.einsum('abcd,cdab->', Z, Z)).real


if __name__ == '__main__':
    s, p = load(sys.argv[1])
    p, nw = {k: np.asarray(v, float) for k, v in p.items()}, int(sys.argv[2])
    c = make_cfg(**json.loads(str(s['cfg'])))
    JOB = c, members(p, c)
    E, mc, cap2, box, U = Engine(c, p), float(s['mc']), 25 * (5 / c.rs) ** 1.55, c.L * c.rs, 1e6 / c.n
    x, _ = E.sample(p, s['x'][:nw], mc, 80, cap2, 11)
    z, _ = E.sample(p, x, mc, 1, cap2, 12)
    d = z - x
    time2 = 2 * np.mean((d - box * np.round(d / box)) ** 2)
    zero = {k: np.zeros_like(p[k]) for k in ('f0', 'f2', 'e0', 'e2', 'cl', 'cq') if k in p}
    seen, plain = [], {k: jnp.asarray(v) for k, v in p.items() if k != 'cq'}

    class Moved(Model):
        def lifts(s, p, X):
            seen.append(X)
            return 0.0

    def coordinates(y):
        seen.clear()
        Moved(c).logpsi({**plain, 'cl': jnp.zeros(1)}, y)
        return seen[-1]

    move, f = jax.jit(jax.vmap(coordinates)), []
    with multiprocessing.Pool() as pool:
        for y in (x, z):
            X = np.concatenate([np.asarray(move(jnp.asarray(y[i : i + 128]))) for i in range(0, nw, 128)])
            T, x2 = np.array(pool.map(second, list(X), chunksize=8)).T
            (a, sa), (b, sb) = (E.run(q, y, 0)[:2] for q in (p, {**p, **zero}))
            g, sg = E.run({**p, **{k: zero[k] for k in ('cl', 'cq') if k in zero}}, y, 0)[:2]
            B = sa * sb * np.exp(a - b)  # the bracket 1 + T + ...
            print('largest difference between the lifts here and in the engine: %.1e of %.1f' % (abs(B - sg * sb * np.exp(g - b) - T).max(), abs(T).max()))
            f.append(x2 / B)
    f, md = np.array(f), np.median(f[0])
    lim = np.quantile(abs(f - md), 0.999)
    f = np.clip(f, md - lim, md + lim)
    e = E.energy(p, x)[0]
    e = np.clip(e, *(np.median(e) + 12 * np.median(abs(e - np.median(e))) * np.array([-1, 1])))
    keys = [k for k in map(str, s['keys']) if k.startswith(OWN)]
    O = E.numbers(p, x, keys)
    dO = E.numbers(p, z, keys) - O
    O, dO = (O - O.mean(0)) / (dO.std(0) + 1e-12), dO / (dO.std(0) + 1e-12)

    def score(f, df, name):
        def gain(i):
            F, D = -np.cov(f[i], e[i])[0, 1], (df[i] ** 2).mean() / time2
            return F, D, F * F / D * U, F / D

        a, J = gain(np.arange(nw)), np.array([gain(np.arange(nw) % 16 != i) for i in range(16)])
        er = np.sqrt(15 / 16 * ((J - J.mean(0)) ** 2).sum(0))
        print(
            '%s: spread of f %.3f, force %.1e +- %.1e, gain %.2f +- %.2f uHa per electron at %.2f +- %.2f times f; the second order of an exponential: %.2f'
            % (name, f.std(), a[0], er[0], a[2], er[2], a[3], er[3], 1 / np.median(B))
        )

    print(
        '%s: E %.1f +- %.1f, bracket %.2f +- %.2f'
        % (sys.argv[1][-40:], e.mean() * U, e.std() / nw**0.5 * U, np.median(B), 1.48 * np.median(abs(B - np.median(B))))
    )
    score(f[0], f[1] - f[0], 'as it is')
    rest, drest, fold = np.zeros(nw), np.zeros(nw), np.arange(nw) % 8
    for k in range(8):  # the share of the state's own numbers, fitted on other walkers
        i = fold != k
        A = dO[i].T @ dO[i]
        w = np.linalg.solve(A + 1e-2 * np.trace(A) / len(A) * np.eye(len(A)), dO[i].T @ (f[1] - f[0])[i])
        rest[~i], drest[~i] = f[0][~i] - O[~i] @ w, (f[1] - f[0])[~i] - dO[~i] @ w
    score(rest, drest, 'without the share of %d own numbers' % len(A))
