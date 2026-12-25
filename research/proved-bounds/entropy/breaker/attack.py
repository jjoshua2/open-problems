"""Directed attack: on small periodic cells with exactly known ground-state energy, push the floor as high as it goes and see whether it passes E0/N.

Cluster: c (a site or a bond), an automorphism i of the cell that keeps c, and the largest connected A found with A and i(A) disjoint, so that
A, c, i(A) fill nearly the whole cell and the condition S(c|A) >= 0 is as strong as it can be.  All automorphisms with overlap give X terms (the largest ones).
Iteration: L <- ln rho_A,  X <- X + a T (ln rho_R - ln rho_Q),  ln T <- ln T - b S(c|A); at the end -T ln lambda_max(Y), and the same formula for
the exact ground state's marginal.  With --cheat the partner condition is broken on purpose (A and i(A) share sites, no valid proof): then the
floor should be able to pass E0/N, which shows that this attack can find a wrong theorem.
usage: python3 attack.py SECONDS [--cheat]"""
import math, sys, time
import numpy as np
import random_test as rt
from random_test import place, reduce_, place_perm, ent, SS

sec, cheat = float(sys.argv[1]), "--cheat" in sys.argv
rng, t0 = np.random.default_rng(3), time.time()
log = lambda m: (lambda w, u: (u * np.log(np.maximum(w, 1e-11 * w[-1]))) @ u.T)(*np.linalg.eigh(m))
todo = [("kagome", [[2, 0], [0, 2]], {"J": 1.}, 1, 7), ("shastry", [[2, 0], [0, 2]], {"J": .8, "Jd": 1.}, 2, 8), ("shastry", [[2, 0], [0, 2]], {"J": .7, "Jd": 1.}, 2, 8),
        ("honeycomb", [[2, 1], [-1, 3]], {"J": 1., "J2": 0.}, 2, 8), ("honeycomb", [[3, 0], [0, 3]], {"J": 1., "J2": .2}, 2, 8), ("kagome", [[2, 1], [-1, 2]], {"J": 1.}, 1, 8),
        ("shuriken", [[2, 0], [0, 1]], {"J": 1.}, 1, 9), ("kagome", [[2, 0], [0, 3]], {"J": 1.}, 1, 8)]
for kind, ext, J, nc, nmax in todo:
    if time.time() - t0 > sec: break
    S, bonds, Gam = rt.cell(kind, ext); N = len(S); conf, st = rt.states(N, bonds, J, rng); E0, psi = st[0]
    orb, need = {}, {}
    for e in bonds:
        if e in orb: continue
        o = {(min(int(a), int(b)), max(int(a), int(b))) for a, b in zip(Gam[:, e[0]], Gam[:, e[1]])}
        for f in o: orb[f] = len(need)
        need[len(need)] = J[bonds[e]] * len(o) / N
    best = None
    for _ in range(4000):                              # cluster with most bonds, all kinds of bonds inside
        c = [int(rng.integers(N))] if nc == 1 else list(list(bonds)[int(rng.integers(len(bonds)))])
        keep = [g for g in Gam if set(g[c].tolist()) == set(c)]; i = keep[int(rng.integers(len(keep)))]
        A = []
        for s in sorted(range(N), key=lambda s: (-sum((min(a, s), max(a, s)) in bonds for a in A + c), rng.random())): pass
        pool = [s for s in range(N) if s not in c]
        while len(A) + len(c) < nmax:
            cand = [s for s in pool if s not in A and (cheat or not ({int(i[a]) for a in A + [s]} & set(A + [s])))]
            if not cand: break
            w = [sum((min(a, s), max(a, s)) in bonds for a in A + c) + .9 * rng.random() for s in cand]; A.append(cand[int(np.argmax(w))])
        P = A + c; inside = [e for e in bonds if e[0] in P and e[1] in P]
        if cheat and not ({int(i[a]) for a in A} & set(A)): continue
        if any(x and k not in {orb[e] for e in inside} for k, x in need.items()): continue
        if best is None or (len(inside), len(P)) > (len(best[2]), len(best[0])): best = (P, A, inside, c)
    P, A, inside, c = best; n, nA = len(P), len(A); ix = {p: k for k, p in enumerate(P)}
    cnt = {k: sum(orb[e] == k for e in inside) for k in need}
    K = sum(need[orb[e]] / cnt[orb[e]] * place(SS, [ix[e[0]], ix[e[1]]], n) for e in inside)
    perms = {tuple(ix[int(g[p])] for p in P) for g in Gam if set(g[P].tolist()) == set(P)}
    maps = {}
    for g in Gam:
        m = tuple((ix[p], ix[int(g[p])]) for p in P if int(g[p]) in ix)
        if 2 <= len(m) < n and any(a != b for a, b in m): maps.setdefault(frozenset(m), m)
    ov = sorted(maps.values(), key=lambda m: -len(m))[:5]; ov = [([a for a, _ in m], [b for _, b in m]) for m in ov]
    X = [np.zeros((1 << len(R),) * 2) for R, _ in ov]; L = np.zeros((1 << nA,) * 2); lt = math.log(.1); al = .8 / max(1, len(ov))
    avg = lambda M: sum(place_perm(M, p, n) for p in perms) / len(perms)
    top_floor, shape = -9., (1 << (n - nA), 1 << nA, 1 << (n - nA), 1 << nA)
    def solve(Kx, L, T):
        M = avg(-Kx / T + np.kron(np.eye(shape[0]), L)); e, V = np.linalg.eigh(M); t = e[-1]; rho = (V * np.exp(e - t)) @ V.T
        return rho, np.einsum("iaib->ab", rho.reshape(shape)), t
    def value(L, Ra, t, T):
        l, U = np.linalg.eigh(L); d = (l[:, None] - l) / 2; d[np.abs(d) < 1e-8] = 1e-8
        return -T * (math.log(np.linalg.eigvalsh((U.T @ Ra @ U) * (d / np.sinh(d)) * np.exp(-(l[:, None] + l) / 2))[-1]) + t)
    limit = time.time() + sec / len(todo); k = 0
    while time.time() < limit:
        k += 1; T = math.exp(lt)
        Kx = K + sum(place(x, R, n) - place(x, Q, n) for x, (R, Q) in zip(X, ov)) if ov else K
        rho, Ra, t = solve(Kx, L, T); z = np.trace(rho); r = rho / z; ra = Ra / z
        if k % 25 == 0:
            L2 = L
            for _ in range(12): _, R2, t2 = solve(Kx, L2, T); L2 = log(R2 / np.trace(R2)); top_floor = max(top_floor, value(L2, *solve(Kx, L2, T)[1:], T)) if _ is not None and k % 50 == 0 else top_floor
            _, R2, t2 = solve(Kx, L2, T); top_floor = max(top_floor, value(L2, R2, t2, T))
        L = log(ra); s = ent(r) - ent(ra); lt = min(max(lt - .5 * max(min(s, .1), -.1), math.log(.004)), math.log(.3))
        for j, (R, Q) in enumerate(ov): X[j] = X[j] + al * T * (log(reduce_(r, R, n)) - log(reduce_(r, Q, n)))
    g = sum(rt.marginal(conf, psi, h[P]) for h in Gam) / len(Gam); sg = ent(g) - ent(np.einsum("iaib->ab", g.reshape(shape)))
    print(f"{kind} {ext} N {N}: cluster {n} (c {len(c)}, bonds inside {len(inside)}), {len(ov)} overlaps, {k} steps, T {math.exp(lt):.4f}, S(c|A) at the end {s:.4f}, in the ground state {sg:.4f}: "
          f"E0/N {E0:.6f}, highest floor {top_floor:.6f}, E0/N - floor {E0 - top_floor:+.6f} {'PASSED E0' if top_floor > E0 else ''}", flush=True)
