"""Search for the best lower-bound certificate on a cluster.  Floating point only: proof.py checks the result.

Any operator h on the cluster whose average over the space group of the lattice equals H per site (plus
commutators [H, A], whose ground-state average is zero) gives E0 / N >= smallest eigenvalue of h.
The search moves weight between equivalent bonds, adds terms that average to zero, and adds commutators.
"""
import ctypes, json, os, subprocess, sys, time
from fractions import Fraction as Fr
from itertools import combinations
from math import comb
import numpy as np
from scipy.optimize import minimize
from lattices import *

_here = os.path.dirname(os.path.abspath(__file__))
_so = os.path.join(_here, "build", "libspins.so")
if not os.path.exists(_so):
    os.makedirs(os.path.dirname(_so), exist_ok=True)
    subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", os.path.join(_here, "spins.cpp"), "-o", _so], check=True)
lib = ctypes.CDLL(_so)
I64, PD = ctypes.c_int64, np.ctypeslib.ndpointer(dtype=np.float64, flags="C")
PI8, PU, PI = (np.ctypeslib.ndpointer(dtype=t, flags="C") for t in (np.int8, np.uint32, np.int32))
lib.sector.argtypes = [ctypes.c_int, ctypes.c_int, PU, PI]; lib.sector.restype = I64
PL = np.ctypeslib.ndpointer(dtype=np.int64, flags="C")
lib.reduce.argtypes = [ctypes.c_int, I64, PU, ctypes.c_int, PI8, ctypes.c_int, PI8, PU, PD, PI, PI8]; lib.reduce.restype = I64
lib.apply.argtypes = [I64, PU, PD, PI, PI8, I64, PI8, PD, ctypes.c_int, PD, PD]; lib.apply.restype = None
lib.project.argtypes = [I64, PU, PD, PI, PI8, I64, PL, PI8, ctypes.c_int, PD, PD]; lib.project.restype = None


def compose(*swaps):
    """The permutation (as a dict without fixed points) of swaps applied left to right."""
    m = {}
    for a, b in swaps:
        for x in (a, b):
            m.setdefault(x, x)
        for x in m:
            m[x] = b if m[x] == a else a if m[x] == b else m[x]
    return {x: y for x, y in m.items() if x != y}


def as_swaps(m):
    """Swaps whose product is the permutation m ."""
    out, m = [], dict(m)
    for x in sorted(m):
        while x in m and m[x] != x:
            y = m[x]
            out.append((x, y))
            m[x] = m[y]; m[y] = y
    return out


class Problem:
    def __init__(s, lat, pts, quad_r2=None, triple=True, triple_r2=None):
        s.lat, s.pts, s.n = lat, list(pts), len(pts)
        assert len(set(pts)) == s.n and all(lat.cell(p) for p in pts)
        s.at = {p: i for i, p in enumerate(s.pts)}
        s.group = s.find_group()
        s.key_cache = {}
        J = lambda i, j: lat.coupling(lat, s.pts[i], s.pts[j])
        s.perms, s.index = [], {}
        # orbits of permutations under the cluster's own symmetry, grouped in classes of the lattice
        classes = {}
        def add(m):
            o = s.cluster_orbit(m)
            k = s.key(m)
            c = classes.setdefault(k, {})
            c.setdefault(min(o), o)
        for i, j in combinations(range(s.n), 2):
            add(compose((i, j)))
        far = lambda q: max(lat.r2(s.pts[a], s.pts[b]) for a, b in combinations(q, 2))
        if quad_r2:
            for q in combinations(range(s.n), 4):
                if far(q) <= quad_r2:
                    a, b, c, d = q
                    for x in (((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))):
                        add(compose(*x))
        s.classes = classes
        # couplings per site of each bond class
        target = {}
        for b in lat.basis:
            for q in lat.sites(3):
                if q != b and lat.coupling(lat, b, q):
                    k = s.key_pts({b: q, q: b})
                    target[k] = target.get(k, 0) + Fr(lat.coupling(lat, b, q)) / (2 * len(lat.basis))
        s.target = target
        s.const = -sum(target.values()) / 4          # S.S = P/2 - 1/4
        cols, base = [], {}
        s.col_info = []
        for k, orbits in classes.items():
            reps = sorted(orbits)
            sizes = [len(orbits[r]) for r in reps]
            if k in target:                          # spread evenly at first
                tot = sum(sizes)
                for r in reps:
                    for m in orbits[r]:
                        base[m] = base.get(m, 0) + float(target[k]) / 2 / tot
            for r, z in zip(reps[1:], sizes[1:]):
                col = {}
                for m in orbits[r]: col[m] = col.get(m, 0) + 1 / z
                for m in orbits[reps[0]]: col[m] = col.get(m, 0) - 1 / sizes[0]
                cols.append(col); s.col_info.append(("move", reps[0], r))
        if set(target) - set(classes):
            raise ValueError("the cluster misses a kind of bond")
        if triple:
            full = {}                                # neighbours of each cluster site, None if one is outside
            for i, p in enumerate(s.pts):
                near = [q for q in s.around(p)]
                full[i] = [(s.at[q], float(lat.coupling(lat, p, q))) for q in near] if all(q in s.at for q in near) else None
            seen = set()
            for t in combinations([i for i in range(s.n) if full[i]], 3):
                if triple_r2 and far(t) > triple_r2: continue
                sig = min(tuple(sorted(g[x] for x in t)) for g in s.group)
                if sig in seen: continue
                seen.add(sig)
                col = s.commutator(t, full)
                if col: cols.append(col); s.col_info.append(("commutator", t))
        # operators = sums of permutations over an orbit of the cluster's symmetry; all weights are per orbit
        orbs = sorted({s.cluster_orbit(dict(m)) for c in cols + [base] for m in c})
        s.orbs, ix = orbs, {m: i for i, o in enumerate(orbs) for m in o}
        s.first = np.cumsum([0] + [len(o) for o in orbs]).astype(np.int64)
        s.members = [m for o in orbs for m in o]
        s.sw = np.zeros((len(s.members), 6), dtype=np.int8)
        for i, m in enumerate(s.members):
            for k, (a, b) in enumerate(as_swaps(dict(m))): s.sw[i, 2 * k:2 * k + 2] = a, b
        s.C = np.zeros((len(cols), len(orbs))); s.b = np.zeros(len(orbs)); s.scale = np.ones(len(cols))
        for a, c in enumerate(cols):
            for m, x in c.items(): s.C[a, ix[m]] = x
            s.scale[a] = np.sqrt((s.C[a] ** 2 * np.diff(s.first)).sum()); s.C[a] /= s.scale[a]
        for m, x in base.items(): s.b[ix[m]] = x
        s.P = len(cols)
        s.make_sectors()

    def involutions(s):
        """A largest set of commuting symmetries of order two (as generators)."""
        e = list(range(s.n)); inv = [g for g in s.group if g != e and [g[x] for x in g] == e]
        mul = lambda a, b: [a[x] for x in b]
        best = []
        for g in inv:
            two = [h for h in inv if h != g and mul(g, h) == mul(h, g)]
            cand = [g] + two[:1]
            if len(cand) > len(best): best = cand
        return best

    def make_sectors(s):
        n, m = s.n, s.n // 2
        d = comb(n, m)
        st, ix = np.zeros(d, np.uint32), np.zeros(1 << n, np.int32)
        lib.sector(n, m, st, ix)
        s.gens = s.involutions(); ng = len(s.gens); flip = int(n % 2 == 0)
        gp = np.array(s.gens, dtype=np.int8).reshape(ng, n) if ng else np.zeros((1, n), np.int8)
        s.sectors = []
        for c in product((1, -1), repeat=ng + flip):
            rep, size, ix, sg = np.zeros(d, np.uint32), np.zeros(d), np.full(1 << n, -1, np.int32), np.zeros(1 << n, np.int8)
            k = lib.reduce(n, d, st, ng, np.ascontiguousarray(gp), flip, np.array(c + (1,), dtype=np.int8), rep, size, ix, sg)
            if k: s.sectors.append(dict(chi=c, d=k, rep=rep[:k].copy(), f=np.sqrt(size[:k]), ix=ix, sg=sg))
        s.dim = d

    def around(s, p):
        c1, c2, b = s.lat.cell(p)
        T = s.lat.T; dx, dy = c1 * T[0][0] + c2 * T[1][0], c1 * T[0][1] + c2 * T[1][1]
        q0 = s.lat.basis[b]
        return [(q[0] + dx, q[1] + dy) for q in s.lat.sites(3) if q != q0 and s.lat.coupling(s.lat, q0, q)]

    def find_group(s):
        out = []
        for op in s.lat.ops:
            img = [s.lat.act(op, p) for p in s.pts]
            for q in s.pts:                          # translation that sends img[0] to q
                dx, dy = q[0] - img[0][0], q[1] - img[0][1]
                T, d = s.lat.T, s.lat.det
                if (dx * T[1][1] - dy * T[1][0]) % d or (-dx * T[0][1] + dy * T[0][0]) % d: continue
                g = [s.at.get((x + dx, y + dy)) for x, y in img]
                if None not in g and g not in out: out.append(g)
        return out

    def cluster_orbit(s, m):
        out = set()
        for g in s.group:
            f = {g[x]: g[y] for x, y in m.items()}
            i = {y: x for x, y in f.items()}
            out.add(tuple(sorted(f.items()))); out.add(tuple(sorted(i.items())))
        return tuple(sorted(out))

    def key(s, m):
        return s.key_pts({s.pts[x]: s.pts[y] for x, y in m.items()})

    def key_pts(s, f):
        best = None
        lat = s.lat
        for h in (f, {y: x for x, y in f.items()}):
            for op in lat.ops:
                g = sorted((lat.act(op, x), lat.act(op, y)) for x, y in h.items())
                c1, c2, _ = lat.cell(g[0][0])
                dx, dy = c1 * lat.T[0][0] + c2 * lat.T[1][0], c1 * lat.T[0][1] + c2 * lat.T[1][1]
                k = tuple(((a - dx, b - dy), (c - dx, d - dy)) for (a, b), (c, d) in g)
                if best is None or k < best: best = k
        return best

    def commutator(s, t, full):
        """[H, A] for A = P_xy P_yz - P_yz P_xy, averaged over the cluster's symmetry, as {permutation: weight}."""
        x, y, z = t
        col = {}
        bonds = {}
        for i in t:
            for j, J in full[i]: bonds[tuple(sorted((i, j)))] = J
        ring = (((x, y), (y, z)), ((y, z), (x, y)))
        def put(w, *sw):
            m = compose(*sw)
            o = s.cluster_orbit(m)
            for k in o: col[k] = col.get(k, 0) + w / len(o)
        for b, J in bonds.items():
            for sign, (p, q) in zip((1, -1), ring):
                put(sign * J, b, p, q)
                put(-sign * J, p, q, b)
        return {m: v for m, v in col.items() if abs(v) > 1e-14}

    def weights(s, th): return s.b + th @ s.C

    def apply(s, q, w, X):
        Y = np.empty_like(X)
        ww = np.repeat(w, np.diff(s.first)); keep = np.abs(ww) > 1e-15
        lib.apply(q["d"], q["rep"], q["f"], q["ix"], q["sg"], int(keep.sum()), np.ascontiguousarray(s.sw[keep]), np.ascontiguousarray(ww[keep]), X.shape[1], X, Y)
        return Y

    def lowest(s, q, w, X, steps=8, rounds=6, tol=1e-5):
        """Block Lanczos from X; returns the lowest Ritz values and vectors."""
        k = X.shape[1]
        X = np.linalg.qr(X)[0]
        steps = max(1, min(steps, q["d"] // k - 1))
        for r in range(rounds):
            V, HV = [np.ascontiguousarray(X)], []
            for _ in range(steps):
                Y = s.apply(q, w, V[-1]); HV.append(Y)
                Q = np.hstack(V)
                Z = Y - Q @ (Q.T @ Y); Z -= Q @ (Q.T @ Z)
                V.append(np.ascontiguousarray(np.linalg.qr(Z)[0]))
            HV.append(s.apply(q, w, V[-1]))
            V, HV = np.hstack(V), np.hstack(HV)
            e, u = np.linalg.eigh((V.T @ HV + HV.T @ V) / 2)
            X = np.ascontiguousarray(V @ u[:, :k])
            res = np.linalg.norm(HV @ u[:, :1] - X[:, :1] * e[0])
            if res < tol: break
        return e[:k], X, res

    def small(s, q, V):
        k = V.shape[1]
        G = np.empty((len(s.orbs), k, k))
        lib.project(q["d"], q["rep"], q["f"], q["ix"], q["sg"], len(s.orbs), s.first, np.ascontiguousarray(s.sw), k, np.ascontiguousarray(V), G)
        A = (s.C @ G.reshape(len(s.orbs), -1)).reshape(s.P, k, k)
        return np.tensordot(s.b, G, 1), A

    def run(s, block=5, iters=60, cap=28, seconds=1e9, verbose=True, th=None, tol=2e-5, start=0.01):
        t0 = time.time()
        rng = np.random.default_rng(1)
        th = np.zeros(s.P) if th is None else th
        X, low = [], []
        for q in s.sectors:
            e, x, _ = s.lowest(q, s.weights(th), rng.normal(size=(q["d"], min(block, q["d"] // 2 or 1))), rounds=10)
            X.append(x); low.append(e[0])
        best, center, V, reach = min(low), th.copy(), list(X), start
        c = float(s.const)
        for it in range(iters):
            parts = [s.small(q, v) for q, v in zip(s.sectors, V)]
            flat = [(a0, a.reshape(s.P, -1)) for a0, a in parts]
            def f(t, T, mu):
                es, us = zip(*(np.linalg.eigh(a0 + (t @ a).reshape(a0.shape)) for a0, a in flat))
                lo = min(e[0] for e in es)
                ps = [np.exp(-(e - lo) / T) for e in es]; z = sum(p.sum() for p in ps)
                g = sum(a @ ((u * (p / z)) @ u.T).ravel() for (a0, a), u, p in zip(flat, us, ps))
                d = t - center
                return -(lo - T * np.log(z) - mu * d @ d), -(g - 2 * mu * d)
            t = center.copy()
            mu = 1e-3 / reach
            for T in (3e-3, 5e-4, 1e-4):
                t = minimize(f, t, args=(T, mu), jac=True, method="L-BFGS-B", options=dict(maxiter=150, maxcor=30)).x
            spectra = [np.linalg.eigh(a0 + (t @ a).reshape(a0.shape)) for a0, a in flat]
            model = min(e[0] for e, _ in spectra)
            w = s.weights(t)
            low = []
            for i, q in enumerate(s.sectors):
                e, X[i], res = s.lowest(q, w, X[i], rounds=4, tol=1e-4)
                low.append(e[0])
            got = min(low)
            if got > best:
                good = (got - best) > 0.3 * (model - best)
                best, center = got, t.copy()
                if good: reach = min(reach * 3, 1e4)
            elif it > 2: reach = max(reach / 2, 1e-4)
            if verbose: print(f"  {it:3d} bound {best + c:.6f}  trial {got + c:.6f}  model {model + c:.6f}  basis {sum(v.shape[1] for v in V)}  reach {reach:.2g}  {time.time() - t0:.0f}s", flush=True)
            if model - best < tol or time.time() - t0 > seconds: break
            for i in range(len(V)):
                e, u = spectra[i]
                W = V[i] @ u[:, :max(1, min(cap - block, int((e < model + 0.25).sum()) + 2))]
                Z = np.hstack([W, X[i]])[:, :s.sectors[i]["d"]]
                V[i] = np.ascontiguousarray(np.linalg.qr(Z)[0])
        s.theta, s.best = center, best
        return best + c


def adopt(big, small):
    """Start the larger problem from the optimum of a smaller one on the same cluster."""
    at = {i: a for a, i in enumerate(big.col_info)}
    th = np.zeros(big.P)
    for a, i in enumerate(small.col_info):
        if i in at: th[at[i]] = small.theta[a] / small.scale[a] * big.scale[at[i]]
    return th
