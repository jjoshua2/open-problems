"""Turn a floating-point optimum into a certificate with rational weights, and find the bound it proves."""
import json
from fractions import Fraction as Fr
import numpy as np
from optimize import as_swaps
import proof


def export(P, lattice, coupling, cells, path, digits=20, margin=2e-6):
    w = {}                                                    # per member, two- and four-spin part only
    for m, x in zip(P.orbs, P.b): w[m] = float(x)
    coms = []
    for a, info in enumerate(P.col_info):
        t = P.theta[a] / P.scale[a]
        if info[0] == "commutator":
            if abs(t) > 1e-9: coms.append([list(info[1]), str(Fr(round(t * 2 ** digits), 2 ** digits))])
            continue
        _, r0, r1 = info
        o0, o1 = P.cluster_orbit(dict(r0)), P.cluster_orbit(dict(r1))
        w[o1] = w.get(o1, 0) + t / len(o1); w[o0] = w.get(o0, 0) - t / len(o0)
    classes = {}
    for o in w: classes.setdefault(P.key(dict(o[0])), []).append(o)
    out = []
    for k, orbits in classes.items():
        target = Fr(P.target.get(k, 0)) / 2
        orbits.sort(key=len)
        x = {o: Fr(round(w[o] * 2 ** digits), 2 ** digits) for o in orbits[1:]}
        first = (target - sum(v * len(o) for o, v in x.items())) / len(orbits[0])
        if k not in P.target and abs(first) + sum(abs(v) for v in x.values()) == 0: continue
        if k not in P.target and len(orbits) == 1: assert abs(w[orbits[0]]) < 1e-12; continue
        x[orbits[0]] = first
        out += [[as_swaps(dict(min(o))), str(v)] for o, v in x.items()]
    cert = dict(lattice=lattice, coupling=coupling, cluster=[list(p) for p in P.pts], cells=cells, weights=out, commutators=coms)
    value = P.best + float(P.const)
    for step in (1, 3, 10, 40, 150):
        cert["bound"] = str(Fr(int(np.floor((value - margin * step) * 10 ** 6)), 10 ** 6))
        ok, bound, sizes = proof.check(cert, cells=False, verbose=False)
        if ok: break
    else:
        raise ArithmeticError("no proof near the optimum")
    json.dump(cert, open(path, "w"), indent=0)
    return float(bound)
