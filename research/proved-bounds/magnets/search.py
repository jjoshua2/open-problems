"""Find and save a certificate on a named cluster.

usage: python3 search.py CLUSTER REACH4 SECONDS [cells...]
CLUSTER  k12 k14 k16 k18 (kagome), s12 s16 (shuriken), ss7_4x4_00 (Shastry-Sutherland J = 0.7, a 4x4 patch
         with corner (0,0)), j1/2_4x4 (square, J2 = 1/2),
         c2/5_16 (16 sites of a chain with J2 = 2/5)
REACH4   squared distance allowed inside four-spin terms and commutators; 0 uses two-spin terms only
cells    periodic cells such as 6x6 (unit cells along the two axes) on which to check the averaging identity
"""
import math, sys
import numpy as np
from fractions import Fraction as Fr
from lattices import chain, kagome, shuriken, shastry, square
from optimize import Problem, adopt
import certify, proof


def grown(L, core, tips):
    pts = list(core)
    for t in tips:
        pts += [q for q in L.sites(4) if q not in pts and L.coupling(L, t, q)]
    return pts


def get(name):
    """(lattice, points, lattice name, coupling) of a named cluster."""
    if name[0] == "k":
        K = kagome(); star = [p for p in K.sites(3) if K.r2(p, (0, 0)) <= 3]
        tips = sorted((p for p in star if K.r2(p, (0, 0)) == 3), key=lambda p: math.atan2(p[1] * 3 ** .5 / 2, p[0] + p[1] / 2))
        use = {"k12": [], "k14": tips[:1], "k16": [tips[0], tips[3]], "k18": tips[::2]}[name]
        return K, grown(K, star, use), "kagome", None
    if name in ("s12", "s16"):
        S = shuriken(); core = [p for p in S.sites(2) if p[0] ** 2 + p[1] ** 2 <= 4]
        tips = sorted((p for p in core if p[0] ** 2 + p[1] ** 2 == 4), key=lambda p: math.atan2(p[1], p[0]))
        return S, grown(S, core, tips if name == "s16" else [tips[0], tips[2]]), "shuriken", None
    if name[0] == "c":
        J2, n = name[1:].split("_"); return chain(Fr(J2)), [(i, 0) for i in range(int(n))], "chain", str(Fr(J2))
    parts = name.split("_"); a, b = map(int, parts[1].split("x"))
    ox, oy = (int(parts[2][0]), int(parts[2][1])) if len(parts) > 2 else (0, 0)
    pts = [(i + ox, j + oy) for i in range(a) for j in range(b)]
    if name.startswith("ss"):
        J = Fr(int(parts[0][2:]), 10); return shastry(J), pts, "shastry", str(J)
    J2 = Fr(parts[0][1:]); return square(J2), pts, "square", str(J2)


if __name__ == "__main__":
    name, reach, seconds = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
    cells = [list(map(int, c.split("x"))) for c in sys.argv[4:]]
    lat, pts, title, coupling = get(name)
    two = Problem(lat, pts, triple=False)
    two.run(seconds=seconds / 6 if reach else seconds, verbose=False)
    print(name, "symmetries", len(two.group), "two-spin", round(two.best + float(two.const), 6), flush=True)
    best = two
    if reach:
        full = Problem(lat, pts, quad_r2=reach, triple=True, triple_r2=reach)
        print("parameters", full.P, "commutators", sum(i[0] == "commutator" for i in full.col_info), "operators", len(full.members), flush=True)
        full.run(seconds=seconds, th=adopt(full, two), start=0.003, iters=400)
        if full.best > two.best: best = full
    path = f"certificates/{name.replace('/', '-')}_r{reach}.json"
    bound = certify.export(best, title, coupling, cells, path)
    print("PROVED", path, bound, flush=True)
