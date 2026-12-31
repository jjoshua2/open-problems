"""Evaluates both sides of the final identity on explicit states of the real L x L cell, by applying matrices to vectors.

    energy with lowered tail  =  floor constant + sum_blocks sum_ijr Z_ijr <O_i(0)' O_j(r)> (+ constant couplings)
                               + lam (<n> - 1) + sum tau <entry> + sum rest_m <moment m>

The means on the right are never expanded in moments except in the last term, whose coefficients come from own.py. All means are
averaged over the translations of the cell and, where the term is not symmetric by itself, over the point group.
States: the cell is tiled by a x b clusters; a state is a product over clusters of (entangled) vectors with up to 7 bosons per site.

    python3 states.py L8_U16.8 ...
"""
import itertools, os, sys, time
import numpy as np
import own
from own import LETTERS, CODE, ADJ, POINT, load

EXTRA = LETTERS + ["b", "bd", "n", "pair", "low"]          # full b, b', n, n(n-1)/2 and its lower bound
X = {x: i for i, x in enumerate(EXTRA)}
D = own.D


def mat(x):
    n = np.arange(D)
    b = np.diag(np.sqrt(n[1:] * 1.0), 1)
    if x in ("b", "bd"): return b if x == "b" else b.T
    if x in ("n", "pair", "low"):
        return np.diag({"n": n * 1.0, "pair": n * (n - 1) / 2, "low": np.where(n > 3, 1.5 * n, n * (n - 1) / 2)}[x])
    return own.matrix(x).astype(float)


MAT = [mat(x) for x in EXTRA]


class State:
    """Product over clusters of shape tile. vectors: (number of kinds, D, ..., D) with one axis per site; kind[cx, cy] says which is where."""

    def __init__(self, L, tile, vectors, kind):
        self.L, self.tile, self.kind = L, tile, np.asarray(kind)
        assert L % tile[0] == 0 and L % tile[1] == 0
        sites = tile[0] * tile[1]
        nl = len(EXTRA)
        self.one = np.zeros((sites, nl), dtype=np.int64)
        self.two = np.full((sites, nl, sites, nl), -1, dtype=np.int64)
        ids = [()]
        for s in range(sites):
            for l in range(1, nl):
                self.one[s, l] = len(ids); ids.append(((s, l),))
        for s, t in itertools.combinations(range(sites), 2):
            for l, m in itertools.product(range(1, nl), repeat=2):
                self.two[s, l, t, m] = self.two[t, m, s, l] = len(ids); ids.append(((s, l), (t, m)))
        T = []
        for v in vectors:
            v = v / np.linalg.norm(v)
            top = np.nonzero(abs(v).reshape(D, -1).max(1))[0].max() if sites == 1 else max(np.nonzero(abs(np.moveaxis(v, a, 0)).reshape(D, -1).max(1))[0].max() for a in range(sites))
            assert top <= D - 4
            cut = tuple([slice(0, top + 3)] * sites)
            V = np.empty((len(ids), (top + 3) ** sites))
            for q, op in enumerate(ids):
                w = v
                for s, l in op:
                    w = np.moveaxis(np.tensordot(MAT[l], w, (1, s)), 0, s)
                V[q] = w[cut].ravel()
            T.append(V @ V.T)
        self.T = np.array(T)
        # translations that give different means
        self.shifts = list(itertools.product(range(L), repeat=2)) if len(vectors) > 1 else list(itertools.product(range(tile[0]), range(tile[1])))

    def halves(self, pos, let):
        """(K,2,2), (K,2) -> cluster numbers and operator ids; two letters in the same cluster are merged."""
        t = np.array(self.tile)
        cl, loc = pos // t, pos % t
        c = cl[..., 0] * (self.L // t[1]) + cl[..., 1]
        s = loc[..., 0] * t[1] + loc[..., 1]
        i = np.where(let > 0, self.one[s, let], 0)
        both = (c[:, 0] == c[:, 1]) & (let > 0).all(1)
        i[both, 0] = self.two[s[both, 0], let[both, 0], s[both, 1], let[both, 1]]
        i[both, 1] = 0
        assert (i >= 0).all()
        return c, i

    def mean(self, lp, ll, rp, rl, shifts=None):
        """Mean of (left)' (right), averaged over the translations; left and right are products of at most two letters."""
        out = np.zeros(len(ll))
        kind = self.kind.ravel()
        shifts = self.shifts if shifts is None else shifts
        for sh in shifts:
            cl, il = self.halves((lp + np.array(sh)) % self.L, ll)
            cr, ir = self.halves((rp + np.array(sh)) % self.L, rl)
            ir = ir.copy()
            v = np.ones(len(ll))
            for s in range(2):
                r = np.zeros(len(ll), dtype=np.int64)
                for t in range(2):
                    same = (il[:, s] > 0) & (ir[:, t] > 0) & (cl[:, s] == cr[:, t])
                    r[same] = ir[same, t]
                    ir[same, t] = 0
                v *= self.T[kind[cl[:, s]], il[:, s], r]
            for t in range(2):
                v *= self.T[kind[cr[:, t]], 0, ir[:, t]]
            out += v
        return out / len(shifts)

    def words(self, words):
        """Means of single products, words = list of [(x, y, name), ...] with at most two letters."""
        p, l = np.zeros((len(words), 2, 2), dtype=np.int64), np.zeros((len(words), 2), dtype=np.int64)
        for a, w in enumerate(words):
            for s, (x, y, n) in enumerate(w): p[a, s], l[a, s] = (x, y), X[n]
        return self.mean(0 * p, 0 * l, p, l)

    def gram(self, Z, pos, let):
        """sum_ijr Z_ijr <O_i(0)' O_j(r)>, averaged over the translations."""
        i, j, x, y = np.nonzero(Z)
        total = 0.0
        for lo in range(0, len(i), 300000):
            c = slice(lo, lo + 300000)
            total += Z[i[c], j[c], x[c], y[c]] @ self.mean(pos[i[c]], let[i[c]], pos[j[c]] + np.stack([x[c], y[c]], 1)[:, None], let[j[c]])
        return total

    def moments(self, p, l):
        """Means of products of four letters; the first two go to the left as adjoints. Average over translations and point group."""
        return np.mean([self.mean(p[:, :2] @ g.T, ADJ[l[:, :2]], p[:, 2:] @ g.T, l[:, 2:]) for g in POINT], axis=0)


class Sites(State):
    """Product state that differs from site to site. Far pairs factorise, so only touching pairs are evaluated one by one."""

    def gram(self, Z, pos, let):
        L, n = self.L, len(pos)
        one = self.T[:, 0, :]                                          # mean of every letter on every site
        at = np.array(self.shifts)
        A = np.ones((n, L * L))
        for s in range(2):
            q = (pos[:, None, s] + at[None]) % L
            A *= one[q[..., 0] * L + q[..., 1], let[:, s, None]]
        Aleft = np.ones((n, L * L))
        for s in range(2):
            q = (pos[:, None, s] + at[None]) % L
            Aleft *= self.T[:, :, 0][q[..., 0] * L + q[..., 1], let[:, s, None]]
        total = 0.0
        for x, y in itertools.product(range(L), repeat=2):
            moved = np.roll(A.reshape(n, L, L), (-x, -y), (1, 2)).reshape(n, -1)
            total += (Z[:, :, x, y] * (Aleft @ moved.T)).sum() / (L * L)
        i, j, x, y = np.nonzero(Z)
        touch = np.zeros(len(i), dtype=bool)
        for s, t in itertools.product(range(2), repeat=2):
            touch |= (let[i, s] > 0) & (let[j, t] > 0) & ((pos[i, s] - pos[j, t] - np.stack([x, y], 1)) % L == 0).all(1)
        i, j, x, y = i[touch], j[touch], x[touch], y[touch]
        far = np.einsum("ax,ax->a", Aleft[i], A.reshape(n, L, L)[j[:, None], (at[None, :, 0] + x[:, None]) % L, (at[None, :, 1] + y[:, None]) % L]) / (L * L)
        near = self.mean(pos[i], let[i], pos[j] + np.stack([x, y], 1)[:, None], let[j])
        return total + Z[i, j, x, y] @ (near - far)

    def moments(self, p, l):
        L = self.L
        one = self.T[:, 0, :].T.ravel()                                # letter * sites + site
        out = np.zeros(len(p))
        for g in POINT:
            q = p @ g.T
            for sh in self.shifts:
                v = np.ones(len(p))
                for s in range(4):
                    w = (q[:, s] + np.array(sh)) % L
                    v *= one[l[:, s] * (L * L) + w[:, 0] * L + w[:, 1]]
                out += v
        return out / (8 * L * L)


def sides(cell, S, code, rest, change=None, log=print):
    d, info, ops = load(cell)
    L, U, N = info["L"], info["U"], info["L"] ** 2
    hop = -2 * (S.words([[(0, 0, "bd"), (1, 0, "b")], [(0, 0, "bd"), (0, 1, "b")]])).sum()
    n, pair, low = S.words([[(0, 0, "n")], [(0, 0, "pair")], [(0, 0, "low")]])
    e, elow = hop + U * pair, hop + U * low
    parts = []
    entry = {}
    for a, o in enumerate(ops):
        Z = d[f"Z{a}"].copy()
        if change: change(a, Z)
        pos, let = np.zeros((len(o), 2, 2), dtype=np.int64), np.zeros((len(o), 2), dtype=np.int64)
        for q, w in enumerate(o):
            for s, (x, y, l) in enumerate(w): pos[q, s], let[q, s] = (x, y), CODE[l]
        total = S.gram(Z, pos, let)
        if info["one"] == a:
            total += d["corner"][0] / N + 2 * d["side"] @ S.words(o)
        parts.append(total)
        entry[a] = pos, let
    tau = 0.0
    least = np.inf
    for a in range(len(ops)):
        pick = np.nonzero(d["tau_at"][:, 0] == a)[0]
        if len(pick):
            pos, let = entry[a]
            _, i, j, x, y = d["tau_at"][pick].T
            m = np.mean([S.mean(pos[i] @ g.T, let[i], (pos[j] + np.stack([x, y], 1)[:, None]) @ g.T, let[j]) for g in POINT], axis=0)
            tau += d["tau"][pick] @ m
            least = min(least, m.min())
    lam = d["lam"][0] * (n - 1)
    assert info["lam_at"][0] == "density" and (abs(d["lam"][1:]) < 1e-20).all()
    # rest: first two letters go to the left as adjoints
    names = [(c >> 15 * np.arange(4)) & 32767 for c in code]
    names = np.array(names)
    p, l = np.stack([names >> 10, names >> 5 & 31], -1), names & 31
    y = S.moments(p, l)
    assert abs(y[0] - 1) < 1e-12
    r = rest.astype(float)
    left = elow - r[0]
    right = sum(parts) + lam + tau + r[1:] @ y[1:]
    log(f"{cell} density {n:.4f}: energy {e:.6f} (tail lowered by {e-elow:.1e}), energy - constant {left:.10f}, certificate {right:.10f}, off by {left-right:+.1e}; "
        f"squares {' '.join(f'{v:.3e}' for v in parts)}, density term {lam:.2e}, positive entries {tau:.2e} (least {least:.1e}), rest {r[1:]@y[1:]:.2e}, moments {y.min():.1e} to {y.max():.3f}", flush=True)
    return left - right, e, n, parts, y


def random_sites(L, seed, sign=False, density=None, top=8):
    """Different random amplitudes on every site, up to top-1 bosons."""
    rng = np.random.default_rng(seed)
    v = np.zeros((L * L, D))
    v[:, :top] = rng.random((L * L, top)) * np.array([0.7, 1, 0.6, 0.4, 0.3, 0.2, 0.15, 0.1])[:top]
    if sign: v *= rng.choice([-1, 1], v.shape)
    if density is not None: v = tuned(v, density)
    return Sites(L, (1, 1), v, np.arange(L * L).reshape(L, L))


def tuned(v, density):
    """Multiplies the amplitudes by z^n so that the mean occupation becomes `density`."""
    n = np.arange(D)
    lo, hi = 1e-3, 10.0
    for _ in range(200):
        z = (lo * hi) ** .5
        w = v * z ** n
        w = w / np.linalg.norm(w, axis=1, keepdims=True)
        if (w**2 @ n).mean() > density: hi = z
        else: lo = z
    return w


def random_cluster(L, tile, seed, sign=False, top=6, fixed=None):
    """One entangled random vector for every cluster; fixed: total number of bosons per cluster (then all <b> vanish)."""
    rng = np.random.default_rng(seed)
    s = tile[0] * tile[1]
    n = np.indices((D,) * s)
    v = rng.random((D,) * s) * np.exp(-0.45 * (n * (n - 1)).sum(0) ** 0.8) * (n < top).all(0)
    if fixed is not None: v = v * (n.sum(0) == fixed)
    if sign: v = v * rng.choice([-1, 1], v.shape)
    return State(L, tile, [v], np.zeros((L // tile[0], L // tile[1]), dtype=int))


if __name__ == "__main__":
    for cell in sys.argv[1:]:
        start = time.time()
        code, rest, size, d, info, ops, _ = own.rest_of(cell)
        L = info["L"]
        print(cell, "certificate read", round(time.time() - start), "s", flush=True)
        worst = 0
        for what, S in (("different positive amplitudes on every site", lambda: random_sites(L, 1, density=1.0)),
                        ("different amplitudes and signs on every site", lambda: random_sites(L, 2, sign=True)),
                        ("2 x 1 dimers", lambda: random_cluster(L, (2, 1), 3, top=8)),
                        ("2 x 2 plaquettes, random signs", lambda: random_cluster(L, (2, 2), 4, sign=True, top=5)),
                        ("2 x 2 plaquettes with 4 bosons", lambda: random_cluster(L, (2, 2), 5, top=5, fixed=4)),
                        ("1 x 2 dimers with 2 bosons", lambda: random_cluster(L, (1, 2), 6, top=5, fixed=2))):
            print("  ", what, flush=True)
            left, e, n, parts, y = sides(cell, S(), code, rest)
            worst = max(worst, abs(left))
            assert min(parts) > -1e-12
            if abs(n - 1) < 1e-9 and "signs" not in what:                  # positive amplitudes, one boson per site: the bounds of steps 4 and 9
                names = [own.decode(c) for c in code]
                single = [names.index([(0, 0, q)]) for q in ("E22", "E33", "R")]
                room = np.array([own.price(c) for c in code]) @ np.append(y[single], 1) - y
                print(f"      energy above the claimed bound; moments from {y.min():.1e} to {y.max():.3f}; least margin of the prices {room[1:].min():.1e}", flush=True)
                assert y.min() >= -1e-13 and y.max() <= 1 + 1e-12 and room[1:].min() > -1e-12 and e > float(rest[0])
        print(cell, f"largest violation of the identity {worst:.1e}   {time.time()-start:.0f} s", flush=True)
