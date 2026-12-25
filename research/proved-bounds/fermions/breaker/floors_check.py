"""Referee's recomputation of floors.csv. Own parser, own free-fermion energies (real-space matrix of the cell), own combination of floors:
a linear program over all proved points (U_i, t'_i, f_i) of the same cell and particle numbers,
    max sum w_i f_i   with  w >= 0, sum w_i = 1, sum w_i t'_i = t', sum w_i U_i <= U
(E0 is concave in (U, t') and does not decrease with U). A printed floor is accepted if it does not exceed this optimum.
Certificate data used: constant and slope found by identity2.py from Z, and the least eigenvalues found by momenta.py."""
import csv, pickle, sys
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0, "/tmp/brk_c")
from momenta import parse

NAMES = ["U8_n0875","U8_tm02_n0875","U8_n1","box4_U8_n0875","box4_U8_n1","U12_n0875","U12_tm05_n0875","U12_tp025_n0875","U4_n0875","U4_n1","U6_n1","U2_n1"]
C = {}
for n in NAMES:
    D = pickle.load(open(f"/tmp/brk_c/{n}.pkl", "rb")); R = pickle.load(open(f"/tmp/brk_c/{n}.res", "rb")); L = pickle.load(open(f"/tmp/brk_c/{n}.low", "rb"))
    C[n] = dict(q=D["q"], mu=float(D["lam"][0]), const=R[1]["const"] - R[1]["left"], loose=R[0]["left"], low=L["low"],
                cost={b["name"]: sum(sum(abs(a) for a, _ in p) * s + abs(m) for p, s, m in zip(b["polys"], b["scale"], b["middle"])) for b in D["blocks"]},
                cost2={b["name"]: sum((sum(abs(a) for a, _ in p) * s + abs(m))**2 for p, s, m in zip(b["polys"], b["scale"], b["middle"])) + b["one"] for b in D["blocks"]})

def free(L, bc, nu, nd, tp):
    V = L[0] * L[1]; h = np.zeros((V, V)); at = lambda x, y: (x % L[0]) * L[1] + y % L[1]
    for x in range(L[0]):
        for y in range(L[1]):
            for dx, dy, t in ((1,0,1.0),(0,1,1.0),(1,1,tp),(1,-1,tp)):
                s = -1.0 if bc == "PA" and not 0 <= y + dy < L[1] else 1.0
                i, j = at(x, y), at(x + dx, y + dy)
                h[i, j] -= t * s; h[j, i] -= t * s
    e = np.linalg.eigvalsh(h)
    return (e[:nu].sum() + e[:nd].sum()) / V - 1e-11
FREE = {}
def points(L, bc, nu, nd, extra_tp):
    n = (nu + nd) / (L[0] * L[1]); out = []
    for name, c in C.items():
        if min(L) < c["q"]["odd"][0]: continue
        lost = sum(max(0.0, -low + 1e-11) * c["cost2"][b] if low < 1e-11 else 0.0 for b, low in c["low"][L, bc].items())
        out.append((float(c["q"]["U"]), float(c["q"]["tp"]), c["const"] + c["mu"] * (n - c["q"]["density"]) - lost, name, lost))
    for s in sorted({0.0, extra_tp} | {p[1] for p in out}):
        k = (L, bc, nu, nd, s)
        if k not in FREE: FREE[k] = free(*k)
        out.append((0.0, s, FREE[k], "free", 0.0))
    return out
def optimum(pts, U, tp):
    r = linprog([-p[2] for p in pts], A_eq=[[1] * len(pts), [p[1] for p in pts]], b_eq=[1, tp], A_ub=[[p[0] for p in pts]], b_ub=[U], bounds=(0, None), method="highs")
    if r.status != 0: return None, ""
    return -r.fun, " + ".join(f"{w:.3f} {p[3]}" for w, p in zip(r.x, pts) if w > 1e-9)

if __name__ == "__main__":
    bad = better = 0; margins = []
    rows = list(csv.DictReader(open("/tmp/brk_c/floors.csv")))
    reg = {r["instance"]: r for r in csv.DictReader(open("/tmp/brk_c/cells.csv"))}
    for r in rows:
        L, bc, Nf, U, tp = parse(r["instance"]); V = L[0] * L[1]
        f = float(r["floor"])
        if U >= 0:
            v, how = optimum(points(L, bc, Nf, Nf, tp), U, tp)
        else:                       # E(-u; a, b) = E(u; a, V - b) - u a : sector (Nf, V - Nf) at +u
            assert tp == 0 and L[0] % 2 == 0 and L[1] % 2 == 0
            v, how = optimum(points(L, bc, Nf, V - Nf, 0.0), -U, 0.0)
            v += U * Nf / V; how = "particle-hole: " + how
        ok = f <= v + 1e-9
        slack = v - f
        eb = float(r["best_energy"]) if r["best_energy"] else None
        flag = "" if ok else "  <<<< PRINTED FLOOR ABOVE MY OPTIMUM"
        if eb is not None and f > eb: flag += "  <<<< ABOVE THE BEST ENERGY"
        old = float(r["old_floor"]) if r["old_floor"] else None
        yes = "yes" if old is None or f > old else "no"
        if yes != r["better"]: flag += "  <<<< better column"
        bad += bool(flag); better += r["better"] == "yes"; margins.append(slack)
        print(f"{r['instance']:58s} printed {f:.6f} mine {v:.8f} slack {slack:.1e} author: {r['certificates']} | mine: {how}{flag}")
    print(len(rows), "rows,", better, "marked better,", bad, "with a flag; slack between", min(margins), "and", max(margins))
