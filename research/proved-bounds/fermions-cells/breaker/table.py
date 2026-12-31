"""Own recomputation of ../floors.csv from ../floors/*.json: own parser, own free energies, linear program over (U, t') for each cell."""
import csv, glob, json, os, sys, math
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/../../fermions-wide/breaker")
from positive import periods
data = {os.path.basename(f)[:-5]: json.load(open(f)) for f in glob.glob(HERE + "/../floors/*.json")}
def free(a, b, anti, n, tp):
    h = np.zeros((a * b, a * b))
    for x in range(a):
        for y in range(b):
            for dx, dy, t in ((1, 0, 1), (0, 1, 1), (1, 1, tp), (1, -1, tp)):
                w = (y + dy) // b; j = (x + dx) % a * b + (y + dy) % b; s = -t * (-1 if anti and w % 2 else 1)
                h[x * b + y, j] += s; h[j, x * b + y] += s
    return 2 * np.sort(np.linalg.eigvalsh(h))[:n].sum() / (a * b)
memo = {}
def points(shape, n2, U_, V):                       # n2 electrons in total on V sites
    (a, _), (_, b), anti = shape; out = []
    for name, d in data.items():
        key = f"{a}x{b}{'A' if anti else ''}"
        if "cell" in d:
            if anti or d["cell"] != [a, b] or n2 != d["density"] * V: continue
            out.append((d["U"], d["tp"], d["value"] - d["lost"][key], name))
        elif min(a, b) >= d["box"]: out.append((d["U"], d["tp"], d["value"] + d["mu"] * (n2 / V - d["density"]) - d["lost"][key], name))
    return out
bad = 0; count = 0; used = {}
for r in csv.DictReader(open(HERE + "/../floors.csv")):
    (T1, T2, anti, n, V, U, tp, copies) = periods(r["instance"]); a, b = T1[0], T2[1]; assert a * b == V * copies
    Vt, nt = V * copies, n * copies; shift = 0.0; n2 = 2 * nt; u = U
    if U < 0: assert tp == 0 and a % 2 == b % 2 == 0; shift = U * nt / Vt; u = -U; n2 = Vt
    P = points((T1, T2, anti), n2, u, Vt)
    if n2 % 2 == 0:
        for s in {tp} | {p[1] for p in P}:
            k = (a, b, anti, n2 // 2, s)
            if k not in memo: memo[k] = free(*k)
            P.append((0.0, s, memo[k], "free"))
    c = [-p[2] for p in P]                           # best convex combination with U' <= U, t' equal
    s = linprog(c, A_ub=[[p[0] for p in P]], b_ub=[u], A_eq=[[1] * len(P), [p[1] for p in P]], b_eq=[1, tp])
    mine = -s.fun + shift; low = float(r["floor"]); e = float(r["best_energy"] or 0); count += 1
    if low > mine + 1e-9 or (r["best_energy"] and low > e): bad += 1; print("ABOVE MINE", r["instance"], low, mine, e, r["certificates"])
    if mine - low > 2e-5: print("  mine higher", r["instance"], low, round(mine, 6), r["certificates"])
    for c_ in r["certificates"].replace("particle-hole ", "").split(" + "): used[c_] = used.get(c_, 0) + 1
print(count, "rows,", bad, "above my value or above the best energy; used", used)
