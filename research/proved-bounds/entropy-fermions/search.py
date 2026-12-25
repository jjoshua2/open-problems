"""Search for a floor from one cluster with an entropy condition (floating point; check.py proves the result).

A cluster is a set of sites C with a subset c.  A symmetry of the lattice keeps c and moves A = C - c off itself, so S(c|A) >= 0.
Unknowns: operators X on overlaps (X on R minus X on h(R) averages to zero), L on every A, and a temperature T per cluster.
Fixed point with Anderson acceleration:  L <- ln rho_A,  X <- X + a T (ln rho_R - ln rho_hR),  ln T <- ln T - b S(c|A)."""
import math, os, pickle, time
from itertools import combinations
import numpy as np
import lattices
from paths import paths, word, lower, raise_

mult = lambda q: q[1] + 1                                                # 2S+1 of a sector (n, 2S)


class Cluster:
    def __init__(s, lat, kind, P, c, dt):
        """P: sites, c: the subset whose entropy given the others is used."""
        P, c = [tuple(p) for p in P], [tuple(p) for p in c]
        s.lat, s.kind, s.n, s.dt = lat, kind, len(P), dt
        assert set(c) <= set(P)
        A = [p for p in P if p not in c]
        s.off = [h for h in lat.reflections(c) if not set(lat.whole(A, h)) & set(A)]
        assert s.off, "no symmetry keeps c and moves the rest off itself"
        s.group = [m for m in lat.maps(P, P, len(P))]
        two = [m for m in s.group if all(m[m[p]] == p for p in P) and any(m[p] != p for p in P)]
        two.sort(key=lambda m: (not {m[p] for p in c} == set(c), sum(m[p] == p for p in P)))
        order, npair = [], 0
        s.mirror = two[0] if two else None
        if two:                                                          # mirror images next to each other
            m = two[0]
            for p in sorted(P, key=lambda p: (lat.r2(p, c[0]) if len(c) == 1 else 0, p), reverse=True):
                if m[p] != p and p not in order: order += [p, m[p]]; npair += 1
            order += [p for p in A if m[p] == p] + [p for p in c if m[p] == p]
        else: order = sorted(A, key=lambda p: (-lat.r2(p, c[0]), p)) + c
        s.P, s.ix, s.c, s.A = order, {p: i for i, p in enumerate(order)}, c, [p for p in order if p not in c]
        s.R = paths(s.n, kind)
        s.pairs = [(2 * i,) for i in range(npair)]                       # makes the exchange of the mirror pairs diagonal
        s.sector = {}
        for S, v in s.R.p.items():
            odd = s.R.odd(s.pairs, S)
            s.sector[S] = [k for k in (np.nonzero(odd == 0)[0], np.nonzero(odd)[0]) if len(k)] if two else [np.arange(len(v))]
        reps, seen = [], set()                                           # one symmetry per coset of the mirror
        for m in s.group:
            key = frozenset((tuple(m[p] for p in s.P), tuple(m[s.mirror[p]] for p in s.P))) if two else tuple(m[p] for p in s.P)
            if key not in seen: seen.add(key); reps.append(word([s.ix[m[p]] for p in s.P]))
        s.reps = reps
        s.regions = []                                                   # (ordered indices, parent or None, word)
        s.at_A = s.region([s.ix[p] for p in s.A])

    def region(s, idx):
        """Register an ordered list of sites; its marginal is taken from the smallest region already present that contains it."""
        idx = tuple(idx)
        for k, r in enumerate(s.regions):
            if r[0] == idx: return k
        best = None
        for k, (o, _, _) in enumerate(s.regions):
            if set(idx) <= set(o) and (best is None or len(o) < len(s.regions[best][0])): best = k
        base = list(range(s.n)) if best is None else list(s.regions[best][0])
        pos = [base.index(i) for i in idx]
        s.regions.append((idx, best, word(pos + [i for i in range(len(base)) if i not in pos])))
        return len(s.regions) - 1

    def cost(s, idx):
        """Rough price of the marginal on idx, and the word it needs."""
        sup = [o for o, _, _ in s.regions if set(idx) <= set(o)]
        base = min(sup, key=len) if sup else tuple(range(s.n))
        pos = [base.index(i) for i in idx]
        return 4. ** len(base) * (3 + len(word(pos + [i for i in range(len(base)) if i not in pos])))

    def zero(s, n, dt=None): return {S: np.zeros((k, k), dt or s.dt) for S, k in paths(n, s.kind).dim.items()}

    def collect(s, ops, out):
        """out += sum of the operators ops[k] on the regions."""
        ops = [None if o is None else {q: x.astype(s.dt) for q, x in o.items()} for o in ops]
        for k in range(len(s.regions) - 1, -1, -1):
            idx, par, w = s.regions[k]
            if ops[k] is None: continue
            if par is None: raise_(s.R, w, len(idx), ops[k], out)
            else:
                n = len(s.regions[par][0])
                if ops[par] is None: ops[par] = s.zero(n)
                raise_(paths(n, s.kind), w, len(idx), ops[k], ops[par])
        return out

    def marginals(s, rho):
        out = []
        for idx, par, w in s.regions: out.append(lower(s.R if par is None else paths(len(s.regions[par][0]), s.kind), w, len(idx), rho if par is None else out[par]))
        return out

    def average(s, M):
        """Average over the symmetries of the cluster, except the mirror, which the sectors take care of."""
        if len(s.reps) == 1: return M
        return {S: sum(s.R.turn(w, S, m) for w in s.reps) / len(s.reps) for S, m in M.items()}

    def spectra(s, M, precision=None):
        """Eigenvectors per S and mirror sector of the averaged M."""
        M = s.average(M)
        out = []
        for S, m in M.items():
            m = s.R.turn(s.pairs, S, m)
            for k in s.sector[S]:
                a = m[np.ix_(k, k)].astype(precision or float)
                w, v = np.linalg.eigh((a + a.T) / 2)
                out.append((S, k, w.astype(float), v))
        return out

    def state(s, spec, lnZ):
        rho = {}
        for S, k, w, v in spec:
            keep = w - lnZ > -60                                          # smaller weights would only be denormal numbers
            f = (v[:, keep] * np.exp((w[keep] - lnZ) / 2)).astype(s.dt)
            if S not in rho: rho[S] = np.zeros((s.R.dim[S],) * 2, s.dt)
            rho[S][np.ix_(k, k)] = f @ f.T
        back = [(j, 1) for (j,) in s.pairs[::-1]]
        return {S: s.R.turn(back, S, r) for S, r in rho.items()}

    def front(s, sites):
        """Word that brings these sites to the front."""
        a = [s.ix[p] for p in sites]
        return word(a + [i for i in range(s.n) if i not in a])


def log_of(rho, clip, precision=float):
    e = {q: np.linalg.eigh(x.astype(precision)) if x.any() else (np.zeros(len(x), precision), np.eye(len(x), dtype=precision)) for q, x in rho.items()}
    top = max(w[-1] for w, _ in e.values())
    return {q: (v * np.log(np.maximum(w, clip * top))) @ v.T for q, (w, v) in e.items()}, e


def entropy(e): return -sum(mult(q) * float((w[w > 0] * np.log(w[w > 0])).sum()) for q, (w, _) in e.items())


class Problem:
    def __init__(s, lat, model, n0, clusters, level=3, extra=0, share=None, dt=np.float64, log=print, overlaps=None, weights=None):
        """model: (kind, operator on a site, {class of bonds: operator}).  n0: density where the floor is wanted; the chemical potential mu
        adapts to it.  clusters: list of (sites, c).  level: overlaps are added until all
        subsets of this size that the lattice makes equivalent are linked; the first `extra` largest ones are taken in any case."""
        s.lat, s.dt, s.n0, s.mu = lat, dt, n0, 0.
        s.kind, s.site, s.bond = model
        s.C = [Cluster(lat, s.kind, P, c, dt) for P, c in clusters]
        s.overlaps = overlaps or []
        if overlaps is None: s.choose(level, extra)
        s.H = s.terms(share or [1.] * len(s.C), weights)
        if overlaps is None: s.overlaps = [s.cheapest(*o) for o in s.overlaps]
        s.where = [(s.C[i].region([s.C[i].ix[p] for p in R]), s.C[j].region([s.C[j].ix[m[p]] for p in R])) for i, j, R, m in s.overlaps]
        s.placements = [len({frozenset(g[p] for p in R) for g in s.C[i].group}) for i, j, R, m in s.overlaps]
        if log: log(f"clusters {[c.n for c in s.C]} symmetries {[len(c.group) for c in s.C]} largest block {max(len(k) for c in s.C for v in c.sector.values() for k in v)} "
                    f"overlaps {[(len(R), i, j) if len(s.C) > 1 else len(R) for i, j, R, m in s.overlaps]}", flush=True)

    def cheapest(s, i, j, R, m):
        """The same overlap up to the symmetries of the clusters, with sites and order chosen so that the marginals are quick."""
        best = None
        a, b = s.C[i], s.C[j]
        for g in a.group:
            for h in b.group:
                pairs = [(g[p], h[m[p]]) for p in R]
                for key in (lambda x: a.ix[x[0]], lambda x: b.ix[x[1]], lambda x: a.ix[x[0]] + b.ix[x[1]]):
                    q = sorted(pairs, key=key); u, v = [a.ix[x] for x, _ in q], [b.ix[y] for _, y in q]
                    t = a.cost(u) + (4. ** len(v) * (3 + len(word([u.index(x) for x in v]))) if i == j and set(u) == set(v) else b.cost(v))
                    if best is None or t < best[0]: best = (t, q)
        q = best[1]
        for c, w in ((a, [a.ix[x] for x, _ in q]), (b, [b.ix[y] for _, y in q])): c.region(w)
        return i, j, [x for x, _ in q], dict(q)

    def choose(s, level, extra):
        parent = {}
        def find(x):
            while parent.setdefault(x, x) != x: parent[x] = parent[parent[x]]; x = parent[x]
            return x
        def link(i, j, R, m, ks):
            new = 0
            for k in ks:
                if k > len(R): continue
                for t in combinations(R, k):
                    a, b = find((i, frozenset(t))), find((j, frozenset(m[p] for p in t)))
                    if a != b: parent[a] = b; new += 1
            return new
        ks = range(1, level + 1)
        for i, c in enumerate(s.C):
            for g in c.group: link(i, i, c.P, g, ks)
        cand = []
        for i, c in enumerate(s.C):
            for j in range(i, len(s.C)):
                for m in s.lat.maps(c.P, s.C[j].P, 1):
                    if (i == j and (len(m) == c.n or all(p == q for p, q in m.items()))): continue
                    R = sorted(m, key=lambda p: c.ix[p])
                    cand.append((-len(R), i != j and -1, i, j, tuple(R), tuple(m[p] for p in R)))
        cand.sort()
        for _, _, i, j, R, Q in cand:
            m = dict(zip(R, Q))
            new = link(i, j, R, m, ks)
            if new or len(s.overlaps) < extra: s.overlaps.append((i, j, list(R), m))

    def terms(s, share, weights=None):
        """The energy per site on the clusters: every class of bonds gets its number per site, spread evenly over the bonds in the clusters,
        and the site term one unit, spread evenly over the sites.  weights: list of (cluster, sites, weight)."""
        lat, need, have = s.lat, {}, {}
        for b in lat.basis:
            for q, J in lat.around(b): k = lat.class_key(b, q); need[k] = need.get(k, 0) + float(J) / 2 / len(lat.basis)
        B = [(i, (p, q), lat.class_key(p, q)) for i, c in enumerate(s.C) for p, q, J in lat.bonds(c.P)]
        for i, p, k in B: have[k] = have.get(k, 0) + share[i]
        assert set(have) == set(need) == set(s.bond), "a kind of bond is missing"
        n = sum(x * c.n for x, c in zip(share, s.C))
        H = [c.zero(c.n) for c in s.C]
        s.weights = weights or [(i, p, need[k] * share[i] / have[k]) for i, p, k in B] + [(i, (p,), share[i] / n) for i, c in enumerate(s.C) for p in c.P]
        for i, p, x in s.weights: raise_(s.C[i].R, s.C[i].front(p), len(p), s.site if len(p) == 1 else s.bond[lat.class_key(*p)], H[i], x)
        return H

    def start(s, T, mu):
        s.mu = mu
        s.X = [{q: np.zeros((k, k), s.dt) for q, k in paths(len(R), s.kind).dim.items()} for i, j, R, m in s.overlaps]
        s.L = [c.zero(len(c.A)) for c in s.C]
        s.lt = [math.log(T)] * len(s.C)

    def operators(s):
        """Operators X (without H) on the regions of every cluster."""
        ops = [[None] * len(c.regions) for c in s.C]
        def put(i, k, X, sg):
            if ops[i][k] is None: ops[i][k] = {q: sg * x for q, x in X.items()}
            else:
                for q, x in X.items(): ops[i][k][q] = ops[i][k][q] + sg * x
        for (i, j, R, m), (a, b), X in zip(s.overlaps, s.where, s.X): put(i, a, X, 1); put(j, b, X, -1)
        return ops

    def exponent(s, i, ops, skip=()):
        c, T = s.C[i], math.exp(s.lt[i])
        o = [None if x is None else {q: -y / T for q, y in x.items()} for x in ops[i]]
        k = c.at_A
        o[k] = {q: s.L[i][q] + (0 if o[k] is None else o[k][q]) for q in s.L[i]}
        return c.collect(o, {S: (-h / T).astype(s.dt) + (s.mu * S[0] / c.n / T * np.eye(len(h), dtype=s.dt)) for S, h in s.H[i].items() if S not in skip})

    def run(s, sec=60, maxit=10**6, m=8, alpha=None, beta=6., clip=1e-6, tol=1e-5, every=5, log=print, save=None, cold=.015, gamma=1.5, precision=None):
        t0, hist, W, k, skip = time.time(), [], None, 0, [()] * len(s.C)
        alpha = alpha or .9 / max(1, len([1 for o in s.overlaps if len(o[2]) > 3])) ** .5
        keysX = [("X", j, q) for j, X in enumerate(s.X) for q in X]
        keysL = [("L", i, q) for i, L in enumerate(s.L) for q in L]
        store = dict(X=s.X, L=s.L)
        while time.time() - t0 < sec and k < maxit:
            k += 1
            ops, marg, value, dens, SC, T = s.operators(), [], s.mu * s.n0, 0., [0.] * len(s.C), [math.exp(x) for x in s.lt]
            new = W is None or k % 8 == 1
            res, Wn, bad = {}, {}, 0.
            if k % 10 == 1: skip = [()] * len(s.C)
            for i, c in enumerate(s.C):
                spec = c.spectra(s.exponent(i, ops, skip[i]), precision)
                top = max(w[-1] for _, _, w, _ in spec)
                lnZ = math.log(sum(mult(S) * np.exp(w - top).sum() for S, _, w, _ in spec)) + top
                skip[i] = {S for S in s.H[i] if max((w[-1] for q, _, w, _ in spec if q == S), default=-np.inf) < lnZ - 50}      # sectors without weight wait for a while
                value -= T[i] * lnZ
                dens += sum(mult(S) * S[0] * float(np.exp(w - lnZ).sum()) for S, _, w, _ in spec) / c.n / len(s.C)
                SC[i] -= sum(mult(S) * float(((w - lnZ) * np.exp(w - lnZ)).sum()) for S, _, w, _ in spec)
                mg = c.marginals(c.state(spec, lnZ)); marg.append(mg)
                ln, e = log_of(mg[c.at_A], clip)
                SC[i] -= entropy(e)
                for q in ln:
                    res["L", i, q] = (ln[q] - s.L[i][q]).astype(np.float32 if s.dt == np.float32 else float)
                    if new: w, v = e[q]; Wn["L", i, q] = (mult(q) ** .25 * (v * np.maximum(w, 1e-12) ** .25) @ v.T).astype(s.dt)
            for j, ((a, b, R, _), (ra, rb)) in enumerate(zip(s.overlaps, s.where)):
                x, y = marg[a][ra], marg[b][rb]
                (lx, ex), (ly, ey) = [log_of(z, 1e-6 if precision else 1e-7, precision or float) for z in (x, y)]
                Tj = min(T[a], T[b])
                for q in x:
                    bad += mult(q) * float(((x[q] - y[q]) ** 2).sum())
                    res["X", j, q] = (alpha * s.placements[j] * Tj * (lx[q] - ly[q])).astype(s.dt)
                    if new: w, v = np.linalg.eigh((x[q].astype(precision or float) + y[q]) / 2); Wn["X", j, q] = (mult(q) ** .25 * (v * np.maximum(w, 1e-12) ** .25) @ v.T / (Tj * s.placements[j]) ** .5).astype(s.dt)
            rl = np.append(-beta * np.array(SC), gamma * (s.n0 - dens))
            if new: W = Wn
            vec = lambda r, l: np.concatenate([(W[x] @ r[x] @ W[x]).ravel().astype(np.float32) for x in keysX + keysL] + [(.1 * l).astype(np.float32)])
            if new: hist = [(a, b, c_, d, vec(c_, d)) for a, b, c_, d, _ in hist]
            cur = {x: store[x[0]][x[1]][x[2]] for x in keysX + keysL}
            hist.append((cur, np.append(s.lt, s.mu), res, rl, vec(res, rl))); hist = hist[-m:]
            r = float(np.linalg.norm(hist[-1][4]))
            s.value, s.bad = value, bad ** .5
            if log and (k % every == 0 or k == 1): log(f"{k:4d} {time.time() - t0:6.1f} s  value {value:.6f}  T {[round(x, 4) for x in T]}  S(c|A) {[round(x, 5) for x in SC]}  mu {s.mu:.4f} density {dens:.4f}  mismatch {s.bad:.1e}  residual {r:.1e}", flush=True)
            if save and k % every == 0: s.save(save)
            if r < tol: break
            G = np.array([[float(np.dot(a[4], b[4])) for a in hist] for b in hist]); G += 1e-9 * np.trace(G) / len(G) * np.eye(len(G))
            co = np.linalg.solve(G, np.ones(len(G))); co /= co.sum()
            if abs(co).max() > 30: hist = hist[-2:]; co = np.array([0., 1.])[-len(hist):]
            for x in keysX + keysL:
                v = sum(ci * (h[0][x] + h[2][x]) for ci, h in zip(co.astype(s.dt), hist))
                store[x[0]][x[1]][x[2]] = (v + v.T) / 2
            lt = sum(ci * (h[1] + h[3]) for ci, h in zip(co, hist))
            s.mu = min(max(float(lt[-1]), s.mu - .5), s.mu + .5)
            s.lt = [min(max(float(x), y - .3, math.log(cold)), y + .3, 0.) for x, y in zip(lt, s.lt)]
        return s.value

    def refine(s, i, its=40, clip=1e-7, m=12, plain=3, tol=3e-6, log=None, precision=None):
        """X and T fixed: L <- ln tr_c exp(-K/T + L) for cluster i, with Anderson acceleration and a few plain steps at the end.
        Returns the value of the certificate (floating point): - T ln lambda_max(Y), before the last step."""
        c, T, hist, W = s.C[i], math.exp(s.lt[i]), [], None
        idx, par, w = c.regions[c.at_A]
        L, s.L[i] = s.L[i], c.zero(len(c.A))
        fixed, s.L[i] = s.exponent(i, s.operators()), L                   # the part without L
        skip = ()
        for k in range(its + plain + 1):
            M = {S: x.copy() for S, x in fixed.items() if S not in skip or k >= its}
            raise_(c.R, w, len(idx), s.L[i], M)
            spec = c.spectra(M, precision if k < its else None); del M       # the last steps in double precision
            top = max(w_[-1] for _, _, w_, _ in spec)
            lnZ = math.log(sum(mult(S) * np.exp(w_ - top).sum() for S, _, w_, _ in spec)) + top
            skip = {S for S in fixed if max((x[-1] for q, _, x, _ in spec if q == S), default=-np.inf) < lnZ - 50}
            rA = lower(c.R, w, len(idx), c.state(spec, lnZ))
            if k == its + plain: break
            new, e = log_of(rA, clip)
            new = {q: x.astype(s.dt) for q, x in new.items()}
            if k >= its: s.L[i] = new; continue
            if k < 8: W = {q: (mult(q) ** .25 * (v * np.maximum(x, 1e-12) ** .2) @ v.T).astype(np.float32) for q, (x, v) in e.items()}
            vec = lambda d: np.concatenate([(W[q] @ d[q] @ W[q]).ravel() for q in d])
            D = {q: (new[q] - s.L[i][q]).astype(np.float32) for q in new}
            hist = ([(a, d, vec(d) if k < 8 else v) for a, d, v in hist] + [(s.L[i], D, vec(D))])[-m:]
            r = float(np.linalg.norm(hist[-1][2]))
            if log: log(f"      L step {k + 1}: value {s.mu * s.n0 - T * lnZ:.7f} residual {r:.1e}", flush=True)
            if r < tol: s.L[i] = new; its = k; continue
            G = np.array([[float(a[2] @ b[2]) for a in hist] for b in hist]); G += 1e-9 * np.trace(G) / len(G) * np.eye(len(G))
            co = np.linalg.solve(G, np.ones(len(G))); co /= co.sum()
            L = {q: sum(x * (h[0][q] + h[1][q]) for x, h in zip(co.astype(s.dt), hist)) for q in new}
            s.L[i] = {q: (x + x.T) / 2 for q, x in L.items()}
        lam = 0.
        for q, x in s.L[i].items():
            l, V = np.linalg.eigh(x.astype(float))
            d = abs(l[:, None] - l[None]) / 2
            y = V.T @ rA[q] @ V * np.where(d < 1e-6, 1., d / np.sinh(np.where(d < 1e-6, 1., d))) * np.exp(-(l[:, None] + l[None]) / 2)
            lam = max(lam, np.linalg.eigvalsh((y + y.T) / 2)[-1])
        return s.mu * s.n0 - T * (math.log(lam) + lnZ)

    def save(s, path):
        pickle.dump(dict(overlaps=s.overlaps, X=s.X, L=s.L, lt=s.lt, mu=s.mu, value=s.value), open(path + ".tmp", "wb"))
        os.replace(path + ".tmp", path)

    def load(s, path):
        d = pickle.load(open(path, "rb"))
        at = {(i, j, tuple(R), tuple(m[p] for p in R)): X for (i, j, R, m), X in zip(d["overlaps"], d["X"])}
        s.X = [{q: x.astype(s.dt) for q, x in at[i, j, tuple(R), tuple(m[p] for p in R)].items()} for i, j, R, m in s.overlaps]
        s.L = [{q: x.astype(s.dt) for q, x in L.items()} for L in d["L"]]
        s.lt, s.mu = d["lt"], d["mu"]


def solve(lat, model, n0, clusters, T=.1, mu=1.8, sec=60, level=3, log=None, **k):
    run = {x: k.pop(x) for x in ("alpha", "beta", "clip", "tol", "every", "maxit", "m", "save", "cold", "gamma", "precision") if x in k}
    p = Problem(lat, model, n0, clusters, level, log=log, **k)
    p.start(T, mu)
    p.run(sec, log=log, **run)
    return p
