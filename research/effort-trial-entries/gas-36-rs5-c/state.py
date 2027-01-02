# 3D electron gas, 18 + 18 electrons in the rect-3x3x2 box at Gamma: open-shell reference, backflow, correlated pair motion, lifts of pairs.
# Prepared by an AI system (Claude).  Apache-2.0.
#
# Contract (QMBL verifier, --state jax:state.py:build): build(instance) returns apply_fn(params, x), x float64 of shape (batch, 108) in bohr,
# the 18 spin-up electrons first; it returns (sign, log|psi|), both of shape (batch,).
#
# 18 electrons of one spin fill the 11 lowest plane waves and 7 of the next 8, so every spin has a hole in an open shell.  With A the matrix of the 19 waves at
# the 18 electrons, n_k (the determinant without wave k, with its sign) is the null vector of A.  The reference is sum_kk' C_kk' n_k(up) n_k'(down): 8 terms
# with holes h and -h and signs that turn with the shell.  On top of it (lengths in rs, r_ij = r_i - r_j, G: reciprocal vectors, g = G/|G|, N = 36):
#   psi = exp(U) Q
#   U   = contact terms (slopes 1/2 and 1/4 per bohr) + sum_pairs sum_G u cos G.r_ij / N + sum_i [V_i v V_i + A_i a A_i],  V_i^f = sum_j sum_G g sin G.r_ij / N, A with cos
#         and the same with W^f = sum_j sum_G g g cos G.r_ij / N
#   wave k of electron i: exp(i k.X_i - k.Z_i.k),  X_i = r_i + sum_j sum_G y g sin G.r_ij / N + sum_ff' (ba_ff' A^f + bw_ff' W^f) V^f' (backflow),  Z_i = sum_j sum_G s g g cos G.r_ij / N
#   Q   = the reference after 1 + sum_pairs tau_ab(r_ij) d_a^i d_b^j + sum l_c / N (k -> K)_up (l -> L)_down,  tau = sum_G t g g cos G.r_ij / N,  K + L = k + l
# and with P_i^t = sum_j r_ij f(r_ij), f = r exp(-r / .45) (1 - (r / radius)^2)^3, over like (t = 0) and unlike partners:  X_i += sum_t kb_t P_i^t,  U += sum_i P_i kv P_i
# u, y, s, t: one number per star of G for like and for unlike spins; l: one per class of lifts related by symmetry.
import functools
import itertools
import math

import jax
import jax.numpy as jnp
import numpy as np

n, N, E, no, nh, F = 18, 36, 108, 19, 9, .4
KIN = lambda v: v[0]**2 + v[1]**2 + 2.25 * v[2]**2
UP = lambda v: tuple(v) > (0, 0, 0)
NEG = lambda v: tuple(-a for a in v)
SYM = np.array([[0, 0, 0, 1, 1, 2], [0, 1, 2, 1, 2, 2]])
AT6 = np.array([[0, 1, 2], [1, 3, 4], [2, 4, 5]])


@functools.lru_cache
def half(top):
    """one of each pair +-G up to |G|^2 = top (in units of (2 pi / Lx)^2), sorted into stars; the star of each"""
    m = int(top**.5) + 1; w = [v for v in itertools.product(range(-m, m + 1), repeat=3) if UP(v) and KIN(v) <= top + 1e-9]
    key = lambda v: (KIN(v), (abs(v[2]), max(abs(v[0]), abs(v[1])), min(abs(v[0]), abs(v[1])))); w.sort(key=lambda v: (key(v), v)); names = sorted({key(v) for v in w})
    at = {k: i for i, k in enumerate(names)}; return np.array(w, float), np.array([at[key(v)] for v in w])


@functools.lru_cache
def lifts(top):
    """lifts (k, l) -> (K, L) of an up and a down electron by at most top: waves used (5 closed, 4 open, then empty), legs (K, k), pairs of legs (up, down, conjugate, class), classes"""
    w = sorted(itertools.product(range(-6, 7), range(-6, 7), range(-5, 6)), key=lambda v: (KIN(v), v)); occ = w[:no]; closed = set(w[:11]); inside = set(occ); is_open = lambda v: v in inside and v not in closed
    aim = [v for v in w if v not in closed and KIN(v) <= 3.25 + top + 1e-9]; aims = set(aim); found = []; count = {}
    turns = [(p, e) for e in itertools.product((1, -1), repeat=3) for p in ((0, 1, 2), (1, 0, 2))]; turn = lambda v, t: tuple(t[1][c] * v[t[0][c]] for c in range(3))
    for k in occ:
        for l in occ:
            for K in aim:
                L = tuple(a + b - c for a, b, c in zip(k, l, K))
                if K == k or L == l or L not in aims or KIN(K) + KIN(L) - KIN(k) - KIN(l) > top + 1e-9 or all(map(is_open, (k, l, K, L))): continue
                key = min(min(turn(a, t) + turn(b, t) + turn(c, t) + turn(d, t) for a, b, c, d in ((k, l, K, L), (l, k, L, K))) for t in turns); found.append((k, l, K, L, key)); count[key] = 1
    names = sorted(count, key=lambda c: (KIN(c[6:9]) + KIN(c[9:]) - KIN(c[:3]) - KIN(c[3:6]), c)); at = {c: i for i, c in enumerate(names)}; waves = [v for v in occ if UP(v)]; legs = {}; out = []
    for f in found:
        for v in f[2:4]:
            if (v if UP(v) else NEG(v)) not in waves: waves.append(v if UP(v) else NEG(v))
    leg = lambda K, k: legs.setdefault((waves.index(K), occ.index(k)), len(legs))
    for k, l, K, L, key in found:
        if UP(K): out.append((leg(K, k), leg(L, l) if UP(L) else leg(NEG(L), NEG(l)), 1. if UP(L) else -1., at[key]))
    return np.array(waves, float), occ, np.array(list(legs)), np.array(out), names


def names(top): return lifts(top)[4]


@functools.lru_cache
def groups(count):
    """the first `count` classes of lifts sorted by transfer K - k: waves used; for each spin its legs (wave, two rows of the inverse and their factors); and for each transfer the legs of both spins, the class of every pair (count: none), and the sign of its imaginary part"""
    waves, occ, legs, table, classes = lifts(8.); table = table[table[:, 3] < count]; w = waves.astype(int); used = sorted(set(range(nh)) | {int(legs[int(i), 0]) for f in table for i in f[:2]}); sides = []; pairs = {}
    def transfer(i): f = tuple(w[legs[i, 0]] - np.array(occ[legs[i, 1]])); return max(f, NEG(f))
    order = []
    for a in (0, 1):
        o = sorted({int(f[a]) for f in table}, key=lambda i: (transfer(i), i)); order.append(o); K = np.array([used.index(legs[i, 0]) for i in o]); kk = [occ[legs[i, 1]] for i in o]; zero = np.array([not any(x) for x in kk]); sign = np.array([0. if not any(x) else 1. if UP(x) else -1. for x in kk])
        at = np.array([0 if not any(x) else [tuple(z) for z in w[:nh]].index(x if UP(x) else NEG(x)) for x in kk]); sides.append((K, np.where(zero, 0, 1 + at), 10 + at, np.where(zero, 1., .5), .5 * sign))
    blocks = []
    for f in sorted({transfer(i) for i in order[0]}):
        i, j = ([k for k, l in enumerate(o) if transfer(l) == f] for o in order); at = np.full((len(i), len(j)), count); sg = np.zeros(at.shape)
        for a, b, conj, c in table:
            if transfer(int(a)) == f: x, z = order[0].index(int(a)) - i[0], order[1].index(int(b)) - j[0]; at[x, z] = int(c); sg[x, z] = -conj
        blocks.append((slice(i[0], i[-1] + 1), slice(j[0], j[-1] + 1), at, sg))
    return waves[used], sides, blocks


def keep(*f):
    """the arrays f, unchanged.  The product with the unit matrix makes the XLA compiler store them; without it, it computes them again for every use"""
    return tuple(jnp.tensordot(np.eye(len(f)), jnp.stack(f), 1))


def cossin(x):
    """cos and sin by their power series at half the angle; the XLA compiler has no vector version of its own"""
    h = np.pi * (x / (2 * np.pi) - jnp.round(x / (2 * np.pi))); y = h * h; c, s = 0., 0.
    for k in range(11, -1, -1): c = c * y + (-1)**k / math.factorial(2 * k); s = s * y + (-1)**k / math.factorial(2 * k + 1)
    s = s * h; return 1 - 2 * s * s, 2 * s * c


# triples (value, slopes along the coordinates on the last axis, Laplacian); (value, None, None) where only the value is asked for
def each(x, f): return tuple(None if y is None else f(y) for y in x)                 # f: linear, acts on the leading axes
def add(*x): return tuple(None if y[0] is None else sum(y[1:], y[0]) for y in zip(*x))


def times(x, y):
    """product of the elements"""
    if x[1] is None: return x[0] * y[0], None, None
    return x[0] * y[0], x[1] * y[0][..., None] + x[0][..., None] * y[1], x[2] * y[0] + x[0] * y[2] + 2 * (x[1] * y[1]).sum(-1)


def mul(x, y):
    """product of matrices"""
    if x[1] is None: return x[0] @ y[0], None, None
    return x[0] @ y[0], jnp.einsum("ije,jk->ike", x[1], y[0]) + jnp.tensordot(x[0], y[1], 1), x[2] @ y[0] + x[0] @ y[2] + 2 * jnp.einsum("ije,jke->ik", x[1], y[1])


def build(instance, top=60., rule=True):                                             # rule=False: plain automatic differentiation, for tests
    p = instance["params"]
    if instance["model"] != "HEG3D" or instance["lattice"] != "rect-3x3x2" or (int(p["N_up"]), int(p["N_dn"])) != (n, n) or p.get("twist", "Gamma") != "Gamma": raise ValueError("this state is for 18 + 18 electrons in the rect-3x3x2 box at Gamma")
    rs = float(p["rs"]); edge = (4 * np.pi * N / 3 / 18)**(1 / 3); box = edge * np.array([3., 3., 2.]); radius = edge; b = 2 * np.pi / box; half_waves, stars = half(top)
    spin = np.repeat([0, 1], n); first, second = np.triu_indices(N, 1); same = spin[first] == spin[second]; twice = np.where(SYM[0] == SYM[1], 1., 2.); mine = (slice(0, n), slice(n, N)); eye = np.eye(n)
    guess = np.array([.05, .1, .1, .1, .1, .1, .3, .25, -.35, .2, .1, .1, .1, .1, .1, -.3, .35, .25, .28]); shell = np.array([6, 7, 8, 9, 15, 16, 17, 18])      # the open waves among (1, cos, sin)
    kinds = np.stack([(spin[:, None] == spin) * (1. - np.eye(N)), (spin[:, None] != spin) * 1.]); apart = eye[:, None, :] - eye[None, :, :]                                        # slope of r_i - r_j along electron k

    def core(q, r, full):
        """(sign, ln|psi|) and with full also the gradient and the Laplacian of ln|psi| (r in rs), by the chain rule carried forward: a triple is (value, slopes along the 108 coordinates on the last axis, Laplacian)"""
        nB, nS, nT, n3 = q["y"].shape[1], q["s"].shape[1], q["t"].shape[1], q["v"].shape[0] // 2; m = int((stars < max(q["u"].shape[1], nB)).sum()); G, st = half_waves[:m] * b, stars[:m]; G2 = (G**2).sum(1); g = G / np.sqrt(G2)[:, None]; gg = g[:, SYM[0]] * g[:, SYM[1]]
        every = lambda f: jnp.concatenate([f, jnp.zeros((2, 1))], 1)[:, np.minimum(st, f.shape[1])]; low = lambda k: int((st < k).sum())
        u, y, s, t = (every(q[k]) for k in "uyst"); c, d = keep(*cossin(r @ G.T)); A, B = (jnp.stack([f[a].sum(0) for a in mine]) for f in (c, d))
        co = jnp.stack([c * (A[spin] - c) + d * (B[spin] - d), c * A[1 - spin] + d * B[1 - spin]]); si = jnp.stack([d * (A[spin] - c) - c * (B[spin] - d), d * A[1 - spin] - c * B[1 - spin]])      # sums over like and unlike partners
        along = lambda f, w: (f[0] * w[0] + f[1] * w[1])

        def pair(x, w, odd):
            """of all pairs i, j of two groups x = (group, group): 2/N sum_G w_G cos (odd: sin) G.(r_i - r_j), w: (waves, components)"""
            k = w.shape[0]; ci, di, cj, dj = c[mine[x[0]], :k], d[mine[x[0]], :k], c[mine[x[1]], :k], d[mine[x[1]], :k]; big = lambda f: (f[:, None] * w.T[None]).reshape(-1, k)
            f = big(di) @ cj.T - big(ci) @ dj.T if odd else big(ci) @ cj.T + big(di) @ dj.T
            return 2 / N * f.reshape(n, -1, n).transpose(0, 2, 1)

        def everyone(w, odd):
            """the same for all 36 x 36 pairs, w: (like, unlike)"""
            f, h, k = pair((0, 0), w[0], odd), pair((1, 1), w[0], odd), pair((0, 1), w[1], odd); return jnp.concatenate([jnp.concatenate([f, k], 1), jnp.concatenate([(-1. if odd else 1.) * k.transpose(1, 0, 2), h], 1)])

        def spread(f, diagonal):
            """(i, j, component, direction) -> slopes of a sum over partners: f along r_j, minus the sum of f along r_i (plus the unit matrix)"""
            f = f * (1 - np.eye(N))[:, :, None, None]; f = f - np.eye(N)[:, :, None, None] * f.sum(1)[:, None]; f = f + np.eye(N)[:, :, None, None] * np.eye(3) if diagonal else f
            return f.transpose(0, 2, 1, 3).reshape(N, f.shape[2], E)

        # ---- pair functions, three-electron terms, coordinates after backflow
        U = (co * u[:, None]).sum() / N; X = r + 2 / N * along(si, y[:, None]) @ g; Z = 2 / N * along(co, s[:, None]) @ gg
        e = r[first] - r[second]; e = e - box * jnp.round(e / box); R = jnp.sqrt((e**2).sum(1)); w = 1 - (R / radius)**2; w = jnp.where(w > 0, w, 0.); size = -rs * np.where(same, .25, .5) * F * jnp.exp(-R / F); U = U + (size * w**3).sum()
        if full:
            h1 = -6 * R / radius**2 * w**2; h2 = -6 / radius**2 * w**2 + 24 * R**2 / radius**4 * w; f1 = size * (h1 - w**3 / F) / R; f2 = size * (w**3 / F**2 - 2 * h1 / F + h2); lap = 2 * (f2 + 2 * f1).sum(); f1 = f1[:, None] * e
            meet = np.zeros((N, len(first))); meet[first, np.arange(len(first))] = 1; meet[second, np.arange(len(first))] = -1; grad = meet @ f1 - 2 / N * along(si, u[:, None]) @ G; lap = lap - 2 / N * (along(co, u[:, None]) @ G2).sum(); grad = grad.reshape(-1)
            k = low(nB); X = X, spread(-everyone([(f[:k, None] * np.sqrt(G2[:k, None])) * gg[:k] for f in y], False)[..., AT6], True), -4 / N * along(si, y[:, None]) @ (g * G2[:, None])
            k = low(nS); f = (gg[:, :, None] * G[:, None])[:k].reshape(k, 18); Z = Z, spread(everyone([v[:k, None] * f for v in s], True).reshape(N, N, 6, 3), False), -4 / N * along(co, s[:, None]) @ (gg * G2[:, None])
        else: X, Z = (X, None, None), (Z, None, None)
        if n3:
            k = low(n3); one = (np.arange(n3)[:, None] == st[:k]) * 1.; size2 = np.array([G2[st == a][0] for a in range(n3)] * 2); A3 = 2 / N * jnp.concatenate([co[a, :, :k] @ one.T for a in (0, 1)], 1); V3 = 2 / N * jnp.concatenate([(si[a, :, :k] @ (one[:, :, None] * g[:k]).transpose(1, 0, 2).reshape(k, -1)).reshape(N, n3, 3) for a in (0, 1)], 1)
            VV, AA = jnp.einsum("fh,iha->ifa", q["v"], V3), A3 @ q["a"]; U = U + (V3 * VV).sum() + (A3 * AA).sum(); tensors = "w" in q
            if tensors: W3 = 2 / N * jnp.concatenate([(co[a, :, :k] @ (one[:, :, None] * gg[:k]).transpose(1, 0, 2).reshape(k, -1)).reshape(N, n3, 6) for a in (0, 1)], 1); WW = jnp.einsum("fh,ihc->ifc", q["w"], W3) * twice; U = U + (W3 * WW).sum()
            if full:
                pick = one.T[:, :, None] * gg[:k, None] * np.sqrt(G2[:k])[:, None, None]; none = np.zeros((k, n3 * 6)); pick = pick.reshape(k, -1); f = everyone([np.concatenate([pick, none], 1), np.concatenate([none, pick], 1)], False).reshape(N, N, 2 * n3, 6)
                dV = spread(-f[..., AT6].reshape(N, N, 6 * n3, 3), False)
                pick = (one.T[:, :, None] * G[:k, None]).reshape(k, -1); none = np.zeros((k, n3 * 3)); dA = spread(everyone([np.concatenate([pick, none], 1), np.concatenate([none, pick], 1)], True).reshape(N, N, 2 * n3, 3), False)
                grad = grad + 2 * VV.reshape(-1) @ dV.reshape(-1, E) + 2 * AA.reshape(-1) @ dA.reshape(-1, E); lap = lap - 4 * ((V3 * VV).sum(2) @ size2).sum() - 4 * ((A3 * AA) @ size2).sum()
                if tensors:
                    pick = (one.T[:, :, None, None] * (gg[:k, :, None] * G[:k, None])[:, None]).reshape(k, -1); none = np.zeros((k, n3 * 18)); dW = spread(everyone([np.concatenate([pick, none], 1), np.concatenate([none, pick], 1)], True).reshape(N, N, 12 * n3, 3), False).reshape(N, 2 * n3, 6, E)
                    grad = grad + 2 * WW.reshape(-1) @ dW.reshape(-1, E); lap = lap - 4 * ((W3 * WW).sum(2) @ size2).sum(); x = (dW * np.sqrt(twice)[:, None]).transpose(1, 0, 2, 3).reshape(2 * n3, -1); lap = lap + 2 * ((x @ x.T) * q["w"]).sum()
                    Vt, At, Wt = (V3, dV.reshape(N, 2 * n3, 3, E), -2 * V3 * size2[:, None]), (A3, dA, -2 * A3 * size2), (W3, dW, -2 * W3 * size2[:, None])
                dV, dA = dV.reshape(N, 2 * n3, 3 * E).transpose(1, 0, 2).reshape(2 * n3, -1), dA.transpose(1, 0, 2).reshape(2 * n3, -1); lap = lap + 2 * ((dV @ dV.T) * q["v"]).sum() + 2 * ((dA @ dA.T) * q["a"]).sum()

            if "kb" in q:                                                                # terms with a kink at zero distance: P_i^t = sum_j r_ij f(R), t: like, unlike; X_i += kb_t P_i^t, U += P_i kv P_i
                e3 = r[:, None] - r[None]; e3 = e3 - box * jnp.round(e3 / box); R3 = jnp.sqrt((e3**2).sum(2) + np.eye(N)); w = 1 - (R3 / radius)**2; w = jnp.where(w > 0, w, 0.); a3 = .45; ex = jnp.exp(-R3 / a3); p0, p1, p2 = R3 * ex, ex * (1 - R3 / a3), ex / a3 * (R3 / a3 - 2)
                f = p0 * w**3; P3 = (jnp.einsum("tij,ij,ija->ita", kinds, f, e3), None, None); kv = jnp.array([[q["kv"][0], .5 * q["kv"][1]], [.5 * q["kv"][1], q["kv"][2]]]); PP = jnp.einsum("tu,iua->ita", kv, P3[0]); U = U + (P3[0] * PP).sum()
                if full:
                    h1 = -6 * R3 / radius**2 * w**2; h2 = -6 / radius**2 * w**2 + 24 * R3**2 / radius**4 * w; f1 = (p1 * w**3 + p0 * h1) / R3; f2 = p2 * w**3 + 2 * p1 * h1 + p0 * h2; J = e3[:, :, :, None] * e3[:, :, None] * f1[..., None, None] + f[..., None, None] * np.eye(3)
                    J = (kinds.transpose(1, 2, 0)[..., None, None] * J[:, :, None]).reshape(N, N, 6, 3); P3 = P3[0], spread(-J, False).reshape(N, 2, 3, E), 2 * jnp.einsum("tij,ij,ija->ita", kinds, f2 + 4 * f1, e3)
                    grad = grad + 2 * jnp.einsum("ita,itae->e", PP, P3[1]); lap = lap + 2 * (PP * P3[2]).sum() + 2 * jnp.einsum("itae,tu,iuae->", P3[1], kv, P3[1])
                X = add(X, each(P3, lambda y: jnp.moveaxis(jnp.tensordot(y, q["kb"], (1, 0)), -1, -1)))

            if tensors:                                                                  # backflow that depends on the other neighbours: X_i += sum_ff' BA_ff' A_f V_f' + BW_ff' W_f V_f'
                if not full: Vt, At, Wt = (V3, None, None), (A3, None, None), (W3, None, None)
                mix = lambda x, f, axis: each(x, lambda y: jnp.moveaxis(jnp.tensordot(y, f, (1, axis)), -1, 1)); a_, c_ = mix(At, q["ba"], 0), mix(Vt, q["bw"], 1)
                X = add(X, each(times(each(a_, lambda y: y[:, :, None]), Vt), lambda y: y.sum(1)), each(times(each(Wt, lambda y: y[:, :, AT6]), each(c_, lambda y: y[:, :, None])), lambda y: y.sum((1, 3))))

        # ---- waves at the new coordinates
        lift = "l" in q and q["l"].shape[0] > 0; waves, sides, blocks = groups(q["l"].shape[0]) if lift else (lifts(8.)[0][:nh], None, None); k = waves * b; k6 = k[:, SYM[0]] * k[:, SYM[1]] * twice; kc = np.concatenate([np.zeros((1, 3)), k[:nh], k[:nh]])
        turn, tilt = X[0] @ k.T, Z[0] @ k6.T; wc, ws = cossin(turn); e = jnp.exp(-tilt); wc, ws = keep(e * wc, e * ws); ln, sign, parts = (U, None, None), 1., []
        if full:
            da, db = jnp.einsum("ice,kc->ike", X[1], k), jnp.einsum("ice,kc->ike", Z[1], k6); la, lb = X[2] @ k.T, Z[2] @ k6.T; one = (db**2).sum(2) - (da**2).sum(2) - lb; two = la - 2 * (da * db).sum(2); C, S = wc[..., None], ws[..., None]
            wc, ws = (wc, -S * da - C * db, wc * one - ws * two), (ws, C * da - S * db, ws * one + wc * two); ln = U, grad, lap
        else: wc, ws = (wc, None, None), (ws, None, None)

        def like(x, h):
            """sum_b tau_ab(r_ij) h_ijb for pairs of like spin (group x): (i, a, j)"""
            t0, t1, t2 = taus[x]; H, dH, lH = h; mid = lambda v: v.transpose(0, 2, 1); v = mid((t0 * H[:, :, None]).sum(3))
            if not full: return v, None, None
            near = dH[..., 3 * n * x:3 * n * (x + 1)].reshape(dH.shape[:3] + (n, 3)); near = (near * apart[:, :, None, :, None]).sum(3); move = (t1 * H[:, :, None, :, None]).sum(3)
            dv = (t0[..., None] * dH[:, :, None]).sum(3); own_ = (move[:, :, :, None] * apart[:, :, None, :, None]).reshape(n, n, 3, 3 * n); pad = jnp.zeros((n, n, 3, 3 * n)); dv = dv + jnp.concatenate([own_, pad] if x == 0 else [pad, own_], 3)
            return v, dv.transpose(0, 2, 1, 3), mid((t2 * H[:, :, None]).sum(3) + (t0 * lH[:, :, None]).sum(3) + 2 * (t1 * near[:, :, None]).sum((3, 4)))

        # ---- each spin: determinant with one more row (the null vector itself), derivatives of its orbitals, the null vectors after pair motion and lifts
        k = low(nT); taus = []; f3 = (gg[:, :, None] * G[:, None])[:k].reshape(k, 18); off = (1 - eye)[:, :, None]
        for a in (0, 1):
            f = (pair((a, a), t[0][:k, None] * gg[:k], False) * off)[..., AT6]; taus.append((f, None, None) if not full else (f, -(pair((a, a), t[0][:k, None] * f3, True) * off).reshape(n, n, 6, 3)[:, :, AT6], -2 * (pair((a, a), (t[0][:k] * G2[:k])[:, None] * gg[:k], False) * off)[..., AT6]))
        for a in (0, 1):
            f, h = each(wc, lambda v: v[mine[a]]), each(ws, lambda v: v[mine[a]]); one, none = jnp.ones((n, 1)), jnp.zeros((n, 1)); M = jnp.concatenate([one, f[0][:, :nh], h[0][:, :nh]], 1); lu = jnp.concatenate([M, guess[None]]); sg, ld = jnp.linalg.slogdet(lu); B = jnp.linalg.inv(lu)
            v = B[:, n]; size = jnp.sqrt((v**2).sum()); v = v / size; B = B[:, :n] - v[:, None] * (v @ B[:, :n]); sign, value_ = sign * sg, ld + jnp.log(size)     # det [M; v] = |null vector| det [M; guess]
            Dk = lambda i: jnp.concatenate([jnp.zeros((n, 1) + h[i].shape[2:]), -h[i][:, :nh], f[i][:, :nh]], 1)
            if full:
                e1 = jnp.zeros((n, 1, E)); dM = jnp.concatenate([e1, f[1][:, :nh], h[1][:, :nh]], 1); lM = jnp.concatenate([none, f[2][:, :nh], h[2][:, :nh]], 1); Bv = jnp.concatenate([B, v[:, None]], 1); W = jnp.einsum("ioe,oj->ije", dM, Bv); WW = jnp.einsum("ile,lje->ij", W[:, :n], W); LW = lM @ Bv
                ln = ln[0] + value_, ln[1] + jnp.einsum("iie->e", W[:, :n]), ln[2] + jnp.trace(LW[:, :n]) - jnp.trace(WW[:, :n]); B = Bv, -jnp.tensordot(B, W, 1), -B @ (LW - 2 * WW)
                D = tuple((x[:, None] * kc.T.reshape((1, 3, no) + (1,) * (x.ndim - 2))).reshape((3 * n,) + x.shape[1:]) for x in (Dk(0), Dk(1), Dk(2)))
            else: ln = ln[0] + value_, None, None; B = jnp.concatenate([B, v[:, None]], 1), None, None; x = Dk(0); D = (x[:, None] * kc.T[None]).reshape(3 * n, no), None, None
            v, vo, Bo = each(B, lambda x: x[:, n]), each(B, lambda x: x[shell, n]), each(B, lambda x: x[shell, :n]); H = mul(D, B); Hv = each(H, lambda x: x[:, n].reshape((n, 3) + x.shape[2:])); own = each(H, lambda x: x[np.arange(3 * n), np.arange(3 * n) // 3].reshape((n, 3) + x.shape[2:]))
            H = each(H, lambda x: x[:, :n].reshape((n, 3, n) + x.shape[2:])); tg = like(a, each(Hv, lambda x: x[None])); fi = each(like(a, each(own, lambda x: x[None])), lambda x: x.sum(2)); R = like(a, each(H, lambda x: jnp.moveaxis(x, 2, 0)))
            ai = add(each(times(H, tg), lambda x: x.sum((1, 2))), each(times(Hv, fi), lambda x: -x.sum(1))); bb = add(each(times(own, fi), lambda x: .5 * x.sum((0, 1))), each(times(H, R), lambda x: -.5 * x.sum((0, 1, 2))))
            null = add(vo, times(vo, each(bb, lambda x: x[None])), each(mul(Bo, each(ai, lambda x: x[:, None])), lambda x: x[:, 0])); Bt = each(Bo, lambda x: jnp.swapaxes(x, 0, 1)[:, None])
            one = add(times(each(own, lambda x: x[:, :, None]), each(vo, lambda x: x[None, None])), each(times(each(Hv, lambda x: x[:, :, None]), Bt), lambda x: -x)); one = each(one, lambda x: x.reshape((3 * n,) + x.shape[2:])); moved = None
            if lift:
                K, r1, r2, h1, h2 = sides[a]; Bq = each(B, lambda x: x[:, :n]); Rc, Rs = mul(Bq, each(f, lambda x: x[:, 5:])), mul(Bq, each(h, lambda x: x[:, 5:])); K = K - 5; sc = lambda x, z: each(x, lambda y: y * z.reshape(z.shape + (1,) * (y.ndim - 1)))
                Rr = add(sc(each(Rc, lambda x: x[r1, K]), h1), sc(each(Rs, lambda x: x[r2, K]), h2)); Ri = add(sc(each(Rs, lambda x: x[r1, K]), h1), sc(each(Rc, lambda x: x[r2, K]), -h2)); vr, vi = sc(each(v, lambda x: x[r1]), h1), sc(each(v, lambda x: x[r2]), -h2)
                Oc, Os = (each(x, lambda x: jnp.swapaxes(x[shell], 0, 1)[K]) for x in (Rc, Rs)); wide = lambda x: each(x, lambda y: y[:, None]); V = each(vo, lambda x: x[None]); minus = lambda x: each(x, lambda y: -y)
                moved = add(times(wide(Rr), V), minus(times(wide(vr), Oc)), times(wide(vi), Os)), add(times(wide(Ri), V), minus(times(wide(vr), Os)), minus(times(wide(vi), Oc)))
            parts.append((null, one, moved))

        # ---- both spins
        C = q["c"]; (n0, o0, m0), (n1, o1, m1) = parts; right = lambda x: each(x, lambda y: jnp.moveaxis(jnp.tensordot(y, C, (1, 1)), -1, 1)); n1 = each(n1, lambda y: jnp.tensordot(C, y, 1)); o1 = right(o1); k = low(nT)
        f = pair((0, 1), t[1][:k, None] * gg[:k], False)[..., AT6].transpose(0, 2, 1, 3).reshape(3 * n, 3 * n); T1 = f @ o1[0]; Q = n0[0] @ n1[0] + (o0[0] * T1).sum(); whole = lambda x, y: x.reshape(-1) @ y.reshape((x.size,) + y.shape[x.ndim:])
        if lift:
            m1 = right(m1[0]), right(m1[1]); numbers = jnp.concatenate([2 / N * q["l"], jnp.zeros(1)]); wr = [numbers[i] for _, _, i, _ in blocks]; wi = [x * j for x, (_, _, _, j) in zip(wr, blocks)]
            left = lambda i, x: jnp.concatenate([w_ @ x[j] for w_, (_, j, _, _) in zip((wr, wi)[i], blocks)]); F0 = [left(i, m1[i][0]) for i in (0, 1)]; Q = Q + (F0[0] * m0[0][0]).sum() + (F0[1] * m0[1][0]).sum()
        if not full: return sign * jnp.sign(Q), ln[0] + jnp.log(jnp.abs(Q))
        g1 = -pair((0, 1), t[1][:k, None] * f3, True).reshape(n, n, 6, 3)[:, :, AT6]; f2 = -2 * pair((0, 1), (t[1][:k] * G2[:k])[:, None] * gg[:k], False)[..., AT6].transpose(0, 2, 1, 3).reshape(3 * n, 3 * n)      # tau of unlike pairs: slope along r_i (i, j, a, b, c), Laplacian in r_i
        T0 = f.T @ o0[0]; o3 = o1[0].reshape(n, 3, 8); o2 = o0[0].reshape(n, 3, 8); inner = jnp.einsum("iap,jbp->ijab", o2, o3); f = keep(f)[0]
        dQ = n1[0] @ n0[1] + n0[0] @ n1[1] + whole(T1, o0[1]) + whole(T0, o1[1]); move = (inner[..., None] * g1).sum((2, 3)); dQ = dQ + jnp.concatenate([move.sum(1).reshape(-1), -move.sum(0).reshape(-1)])
        lQ = n1[0] @ n0[2] + n0[0] @ n1[2] + (T1 * o0[2]).sum() + (T0 * o1[2]).sum() + 2 * (n0[1] * n1[1]).sum() + 2 * (o0[1] * jnp.tensordot(f, o1[1], 1)).sum() + ((o0[0] @ o1[0].T) * f2).sum()
        near = lambda x, i: x.reshape(n, 3, 8, 2, n, 3)[:, :, :, i]                                                                 # slopes of the terms of one spin along electrons of one spin
        me = np.arange(n); own = lambda x, i: near(x, i)[me, :, :, me]; x = jnp.einsum("iapc,jbp->ijabc", own(o0[1], 0), o3) - jnp.einsum("iapjc,jbp->ijabc", near(o0[1], 1), o3) + jnp.einsum("iap,jbpic->ijabc", o2, near(o1[1], 0)) - jnp.einsum("iap,jbpc->ijabc", o2, own(o1[1], 1)); lQ = lQ + 2 * (x * g1).sum()
        if lift:
            for i, w_ in ((0, wr), (1, wi)):
                F1 = jnp.concatenate([x.T @ m0[i][0][k] for x, (k, _, _, _) in zip(w_, blocks)]); dQ = dQ + whole(F0[i], m0[i][1]) + whole(F1, m1[i][1]); lQ = lQ + (F0[i] * m0[i][2]).sum() + (F1 * m1[i][2]).sum()
                for x, (k, l, _, _) in zip(w_, blocks): lQ = lQ + 2 * (m0[i][1][k] * jnp.tensordot(x, m1[i][1][l], 1)).sum()
        dQ = dQ / Q; return ln[1] + dQ, ln[2] + lQ / Q - (dQ**2).sum()

    @jax.custom_jvp
    def psi(q, r): return core(q, r, False)

    @psi.defjvp
    def follow(primals, tangents):
        """first derivatives by the closed formulas; the second term is zero at r and gives the verifier's second derivatives the right sum, the Laplacian"""
        (q, r), dr = primals, tangents[1]; q0, r0 = jax.lax.stop_gradient(primals); grad, lap = core(q0, r0, True); sign, ln = psi(q, r)
        return (sign, ln), (jnp.zeros_like(sign), grad @ dr.reshape(-1) + ((r - r0) * dr).sum() / E * lap)

    def apply_fn(params, x):
        q = {k: jnp.asarray(v) for k, v in params.items()}

        def single(y): r = y.reshape(N, 3) / rs; return psi(jax.tree.map(lambda f: f + 0 * r[0, 0], q), r) if rule else core(q, r, False)
        one_by_one = isinstance(x.shape[0], int) and x.shape[0] > 1 and jax.default_backend() == "cpu"                                  # keeps a configuration in the processor cache
        return jax.lax.map(single, x) if one_by_one else jax.vmap(single)(x)

    apply_fn.core = core
    return apply_fn
