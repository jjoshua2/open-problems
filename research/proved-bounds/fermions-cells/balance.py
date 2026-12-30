"""python3 balance.py name '{relaxation}' '[[rho, steps, rescale?], ...]' : search with operators rescaled so that Gram and dual matrices have like size"""
import json, sys, time, os
import relax, certify, solve
import numpy as np

def factors(P, S, rho, log=print):
    """Powers of 2 by which each operator should be multiplied: (Z_ii / G_ii / rho)^(1/4)."""
    g = [x / b.size for b, x in zip(P.blocks, P.collect(S.view(S.s)))]
    z = [-S.rho * x / b.size for b, x in zip(P.blocks, P.collect(S.view(S.u)))]
    out = []
    for b, G, Z in zip(P.blocks, g, z):
        i, j, r = b.rows
        own = np.nonzero((i == j) & (r == 0).all(axis=1))[0]
        s, d = np.zeros(b.n), np.zeros(b.n)
        s[i[own]], d[i[own]] = G[own], Z[own]
        s, d = (np.max([x[b.to[k]] for k in range(len(b.to))], axis=0) for x in (s, d))
        ratio = np.maximum(d, 0) / np.maximum(s, 1e-9)
        mid = d.sum() / s.sum()
        ratio = np.clip(ratio, mid / 1000, mid * 1000)
        f = 2.0**np.rint(np.log2(np.maximum(ratio, 1e-7) / rho) / 4)
        out.append(f)
        log(f"  {b.name}: G {s.sum():.3f} Z {d.sum():.5f} factors {f.min():g} to {f.max():g}, scales {(b.scale*f).min():g} to {(b.scale*f).max():g}", flush=True)
    return out

if __name__ == "__main__":
    name, q = sys.argv[1], dict(certify.DEFAULT, **json.loads(sys.argv[2]))
    t0 = time.time()
    P = relax.build(q, log=lambda *a, **k: print(*a, f"[{time.time()-t0:.0f}s]", flush=True))
    P = certify.centered(P)
    dress = os.environ.get("DRESS", "1") == "1"
    S, z, lam = certify.iterate(P, [[3e-2, 60], [1e-2, 60]], print)
    y = S.y.copy()
    if any(b.one for b in P.blocks): P.center(y=y)
    if dress: P.dress(y)
    S = solve.Solver(P, 1e-2)
    w = S.start_at(P.matrices(P.forms(y)), [np.zeros(len(b.count)) for b in P.blocks])
    S.step(w, 1.5)
    for rho, n, again in json.loads(sys.argv[3]):
        if again and again != 2:
            f = factors(P, S, rho)
            state = S.state()
            P.rescale(scales=[b.scale * x for b, x in zip(P.blocks, f)])
            S = solve.Solver(P, rho)
            w = S.start_from(state, f)
        else:
            S.change(rho); w = S.w if hasattr(S, "w") else None
        z, lam = S.run(n, every=40, w=w)
        np.save(f"build/bal_{name}.npy", S.state())
        print(f"[{time.time()-t0:.0f}s]", flush=True)
