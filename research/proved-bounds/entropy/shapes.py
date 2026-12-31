"""Rank cluster shapes: grow clusters from c by whole units (triangles, tetrahedra, or bonds where there are none), keep the best few
at every size.
usage: python3 shapes.py LATTICE LARGEST BEAM SECONDS [c sites such as "1,0;0,1" ...]
       python3 shapes.py LATTICE LARGEST BEAM SECONDS @FILE      (FILE: a list of (sites, c) to continue from)"""
import ast, sys, time
import numpy as np
import lattices
from search import solve


def canonical(lat, P, c):
    best = None
    for op in lat.ops:
        Q = [lat.act(op, p) for p in P]; d = [lat.act(op, p) for p in c]
        for q in d:                                                       # translate a site of c to its basis position
            t = lattices.sub(lat.basis[lat.cell(q)[1]], q)
            k = (tuple(sorted(lattices.add(x, t) for x in d)), tuple(sorted(lattices.add(x, t) for x in Q)))
            if best is None or k < best: best = k
    return best


def allowed(lat, P, c):
    A = [p for p in P if p not in c]
    return any(not set(lat.whole(A, h)) & set(A) for h in lat.reflections(c))


def units(lat, p):
    """Largest sets of mutual neighbours that contain p."""
    near = {q for q, _ in lat.around(p)}
    out = []
    def go(U, cand):
        if not cand: out.append(frozenset(U)); return
        for q in list(cand): go(U | {q}, cand & {r for r, _ in lat.around(q)})
    go({p}, near)
    return {u for u in out if not any(u < v for v in out)}


def grow(lat, seeds, largest, beam, sec, log=print, single=False, **k):
    """seeds: list of (P, c).  Returns {size: [(value, P, c)]}."""
    level, done, out = {}, set(), {}
    for P, c in seeds: level.setdefault(len(P), []).append((tuple(sorted(P)), tuple(sorted(c))))
    size = min(level)
    while size <= largest:
        rows, t0 = [], time.time()
        for P, c in level.get(size, []):
            key = canonical(lat, P, c)
            if key in done or not allowed(lat, P, c): continue
            done.add(key)
            try: p = solve(lat, [(list(P), list(c))], sec=sec, tol=1e-3, clip=1e-7, maxit=30, level=3, **k)
            except (AssertionError, np.linalg.LinAlgError): v, b = -9., 0
            else: v, b = p.value, p.bad
            rows.append((v, P, c, b, len(p.C[0].group)))
            if size > 11: log("  tried", size, round(v, 6), f"{b:.0e}", c, P, flush=True)
        rows.sort(reverse=True)
        out[size] = rows
        for v, P, c, b, g in rows[:beam + 2]: log(size, round(v, 6), f"{b:.0e}", "group", g, "c =", c, P, flush=True)
        if rows: log(f"   {len(rows)} shapes in {time.time() - t0:.0f} s", flush=True)
        for v, P, c, b, g in rows[:beam]:
            new = {frozenset(u) - set(P) for p in P for u in units(lat, p)}
            if single: new |= {frozenset([q]) for p in P for q, _ in lat.around(p)}
            for u in new:
                u = u - set(P)
                if u: level.setdefault(size + len(u), []).append((tuple(sorted(P + tuple(u))), c))
        size += 1
    return out


if __name__ == "__main__":
    lat = lattices.get(sys.argv[1])
    largest, beam, sec = int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
    start = []
    if len(sys.argv) > 5 and sys.argv[5][0] == "@": start, seeds = ast.literal_eval(open(sys.argv[5][1:]).read()), []
    elif len(sys.argv) > 5: seeds = [tuple(tuple(int(x) for x in p.split(",")) for p in a.split(";")) for a in sys.argv[5:]]
    else: seeds = [(b,) for b in lat.basis]
    for c in seeds:
        for b in c:
            for u in units(lat, b):
                P = tuple(sorted(set(c) | u))
                if set(P) != set(c) and allowed(lat, P, c): start.append((P, c))
    t = time.time()
    grow(lat, start, largest, beam, sec)
    print("done", round(time.time() - t), "s")
