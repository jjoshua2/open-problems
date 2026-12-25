"""Referee's own floors for all cells, comparison with the printed table, the registry, the entropy floors and the best energies; writes verdict.csv.

    python3 table.py WORKDIR FLOORS.csv OUT.csv NAME ...          (NAME: certificates of fermions-wide that passed identity.py and positive.py)

Points of one cell (torus; open sides doubled) at fixed electron numbers:  f_i = constant - left - tolerance + mu (n - n0) - lifts  at (U_i, t'_i), and the exact free
energy at U = 0 (a second program adds the refereed certificates of ../entropy-fermions; it is used where it wins). E0 is concave in (U, t') and does not decrease with U, so  max sum w_i f_i,  w >= 0, sum w = 1, sum w t'_i = t', sum w U_i <= U  is a floor (linear program).
U < 0, t' = 0, even sides: E(-u; a, b) = E(u; a, V - b) - u a.  The 12 certificates of ../fermions keep the constants that their referee confirmed."""
import sys, csv, json, pickle, os, math, glob
import numpy as np
from fractions import Fraction as Fr
from decimal import Decimal, ROUND_FLOOR
from scipy.optimize import linprog
from positive import periods
W, floors, out, names = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
ROOT = "/home/user/open-problems/research/proved-bounds"
TRIAL = {"Hubbard/square_64_O_28_8", "Hubbard/rectangular-6x16_96_O_42_8", "Hubbard/square_36_P_12_4", "Hubbard/square_36_P_24_4"}
ident = json.load(open(f"{W}/identity.json"))
C = {}
for n in names + sorted(os.path.basename(f)[:-9] for f in glob.glob(f"{W}/U*.low.json")):
    D = json.load(open(f"{W}/{n}.head.json"))
    low = {(tuple(c[0]), tuple(c[1]), c[2], b): c[3] for b, x in json.load(open(f"{W}/{n}.low.json")).items() for c in x["cells"]}
    cost = {b: x["cost"] for b, x in json.load(open(f"{W}/{n}.low.json")).items()}
    v = ident[n]["constant"] - ident[n]["left"] - ident[n]["tol"] if n in ident else D["value"]
    C[n] = dict(U=float(D["U"]), tp=float(D["tp"]), n0=D["density"], mu=D["mu"], value=v - 1e-9, low=low, cost=cost, wide=n in names)
    if n in ident: assert abs(D["value"] - v) < 1e-8 and ident[n]["mu"] == D["mu"]
def lift(c, cell):
    return sum(max(0.0, -c["low"][(*cell, b)] + 1e-11) * x for b, x in c["cost"].items() if c["low"][(*cell, b)] < 1e-10)
FREE = {}
def free(cell, tp):
    """Sorted one-electron energies from the hopping matrix of the cell."""
    if (cell, tp) not in FREE:
        T1, T2, anti = cell
        sites = [(x, y) for x in range(T1[0]) for y in range(T2[1])]
        at = {s: i for i, s in enumerate(sites)}; H = np.zeros((len(sites),) * 2)
        for (x, y), i in at.items():
            for dx, dy, t in ((1, 0, 1.0), (0, 1, 1.0), (1, 1, tp), (1, -1, tp)):
                X, Y = x + dx, y + dy; s = -1.0 if anti and not 0 <= Y < T2[1] else 1.0
                j = at[X % T1[0], Y % T2[1]]; H[i, j] -= t * s; H[j, i] -= t * s
        FREE[cell, tp] = np.linalg.eigvalsh(H)
    return FREE[cell, tp]
def free_tilted(cell, tp):
    (a, b), N = cell[0], cell[0][0]**2 + cell[0][1]**2
    ks = {((a * m - b * n) % N, (b * m + a * n) % N) for m in range(N) for n in range(N)}; assert len(ks) == N
    c = lambda x: math.cos(2 * math.pi * x / N)
    return np.sort([-2 * (c(x) + c(y)) - 4 * tp * c(x) * c(y) for x, y in ks])
# certificates of ../entropy-fermions as further points: value + mu n on every torus with sides >= 5 and the 50-site ones; values of their referee's table, 1e-5 taken off
# U12 and U12_tm03 have more steps for L since 03:07 (same X, T, mu); the new values are confirmed with their referee's refeval.py and an own L (logs/entropy_*.log)
ENT = {"U12": (12, 0, -2.7301333, 2.2884), "U12_tm03": (12, -.3, -2.5704765, 2.0716), "U12_tp025_7": (12, .25, -3.3060449, 2.8596), "U15_7": (15, 0, -2.6673100, 2.2612), "U8": (8, 0, -2.6074073, 1.981),
       "U8_n1": (8, 0, -4.5797061, 4.0), "U8_tm02": (8, -.2, -2.3266471, 1.6681), "U8_tm03_7": (8, -.3, -2.2626570, 1.5574)}
def floor(cell, V, up, dn, U, tp, ent=False):
    n = (up + dn) / V; pts = [(float(u), float(t), v - 1e-5 + mu * n, "entropy " + name) for name, (u, t, v, mu) in ENT.items()] if ent else []
    for name, c in C.items():
        pts.append((c["U"], c["tp"], c["value"] + c["mu"] * (n - c["n0"]) - lift(c, cell), name))
    for t in sorted({0.0, tp} | {p[1] for p in pts}):
        e = free(cell, t) if cell[0][1] == 0 else free_tilted(cell, t)
        pts.append((0.0, t, (e[:up].sum() + e[:dn].sum()) / V - 1e-10, "free"))
    r = linprog([-p[2] for p in pts], A_eq=[[1] * len(pts), [p[1] for p in pts]], b_eq=[1, tp], A_ub=[[p[0] for p in pts]], b_ub=[U], bounds=(0, None), method="highs")
    w = np.maximum(r.x, 0); w /= w.sum()                                   # check the point by hand
    assert abs(sum(a * p[1] for a, p in zip(w, pts)) - tp) < 1e-9 and sum(a * p[0] for a, p in zip(w, pts)) < U + 1e-9
    return sum(a * p[2] for a, p in zip(w, pts)) - 1e-9, " + ".join(f"{a:.3f} {p[3]}" for a, p in zip(w, pts) if a > 1e-9)
def down(x): return str(Decimal(float(x)).quantize(Decimal("0.000001"), ROUND_FLOOR))
sys.path.insert(0, "/tmp"); sys.argv = ["x"]
import gaps
entropy = {}
for f in (f"{ROOT}/entropy-fermions/breaker/verdict.csv", f"{ROOT}/entropy-fermions/breaker/extra.csv"):
    for r in csv.DictReader(open(f)):
        v = r.get("floor_to_register") or r.get("printed_floor") or r.get("floor")
        if v: entropy[r["instance"]] = float(v)
printed = {r["instance"]: r for r in csv.DictReader(open(floors))}
for r in csv.DictReader(open(floors.replace("floors.csv", "lines.csv"))) if os.path.exists(floors.replace("floors.csv", "lines.csv")) else []:       # lines to entropy certificates
    if float(r["floor"]) > float(printed.get(r["instance"], {}).get("floor", -9)): printed[r["instance"]] = dict(r, line=1)
cells = {r["instance"]: r for r in csv.DictReader(open(f"{ROOT}/fermions-wide/cells.csv"))}
more = [i for i in set(gaps.E) | set(gaps.best) if i.startswith("Hubbard/") and i not in cells and periods(i)]
rows = []; flags = 0
COLUMNS = "instance printed_floor referee_value floor_to_register registered_now registered_method entropy_floor best_energy gap certificates floor_without_entropy_lines proved_by verdict".split()
for i in sorted(set(cells) | set(more)):
    p = periods(i)
    if not p: continue
    T1, T2, anti, n, V, U, tp, copies = p
    if min(max(map(abs, T1)), max(map(abs, T2))) < 5 or (T1, T2, anti) not in {k[:3] for k in C[names[0]]["low"]}: continue
    if i in TRIAL:                                                            # held back: not evaluated at all
        rows.append(dict.fromkeys(COLUMNS, "") | dict(instance=i, verdict="do not register (trial cell, not evaluated)")); continue
    cell, N, Nup = (T1, T2, anti), V * copies, n * copies
    def both(ent):
        if T1 == (5, 5): return min(floor(c, N, Nup, Nup, U, tp, ent) for c in (cell, ((7, 1), (-1, 7), False)))       # the benchmark does not say which 50 sites
        if U > 0: return floor(cell, N, Nup, Nup, U, tp, ent)
        assert tp == 0 and T1[1] == 0 and T1[0] % 2 == 0 == T2[1] % 2
        v, how = floor(cell, N, Nup, N - Nup, -U, 0.0, ent); return v + U * Nup / N, "particle-hole: " + how
    v, how = both(False); v2, how2 = both(True); own = v
    e = [float(x) for x in (cells.get(i, {}).get("best_energy"), gaps.E.get(i)) if x]; e = min(e) if e else None
    reg = gaps.best.get(i); ent = max([x for x in (entropy.get(i), float(cells[i]["entropy"]) if cells.get(i, {}).get("entropy") else None) if x is not None], default=None); pr = printed.get(i, {}).get("floor")
    note = []
    if pr and float(pr) > (v2 if printed[i].get("line") else own): note.append("PRINTED FLOOR ABOVE MINE")
    if e is not None and max(v, v2) > e: note.append("ABOVE THE BEST ENERGY")
    flags += bool(note)
    # what goes to the registry: the printed floor if it is almost as good as mine (so that the author's replay proves the same number), else mine
    old = max([x for x in (reg and reg[0], ent) if x is not None], default=None)
    f = down(v); f2 = down(v2)
    line = "entropy" in how2 and " + " in how2 and float(f2) > max([float(f)] + ([old] if old is not None else []))
    if line: how, v, f = how2, v2, f2                                        # the better of the two programs
    same = pr and 0 <= v - float(pr) < 2e-3
    if same and (old is None or float(pr) > old): f = down(float(pr) + 1e-9)  # (else: my lifts are smaller, and only my number may beat the older floor)
    if not any(c in how for c in names): verdict = "do not register (no new certificate behind it)"
    elif old is not None and float(f) <= old: verdict = "do not register (valid, but there is a better floor)"
    else: verdict = "register"
    rows.append(dict(instance=i, printed_floor=pr or "", referee_value=f"{v:.8f}", floor_to_register=f if verdict == "register" else "", registered_now="" if not reg else reg[0], registered_method="" if not reg else reg[2],
                     entropy_floor="" if ent is None else ent, best_energy="" if e is None else e, gap="" if e is None else f"{(e - float(f)) / abs(e):.1%}", certificates=how, floor_without_entropy_lines=down(own),
                     proved_by="" if verdict != "register" else "breaker/table.py only" if not pr or abs(float(f) - float(pr)) > 1e-9 else ("lines.py" if printed[i].get("line") else "replay.py") + " and breaker/table.py", verdict="; ".join([verdict] + note)))
for i in sorted(set(printed) - {r["instance"] for r in rows}):                # cells with a side of 4 sites: nothing new holds there
    assert min(max(map(abs, T)) for T in periods(i)[:2]) == 4 and "mid_" not in printed[i]["certificates"]
    rows.append(dict.fromkeys(COLUMNS, "") | dict(instance=i, printed_floor=printed[i]["floor"], best_energy=gaps.E.get(i) or "", certificates=printed[i]["certificates"], verdict="do not register (4 sites wide: no new certificate holds there)"))
assert not printed.keys() & TRIAL
rows.sort(key=lambda r: r["instance"])
with open(out, "w", newline="") as g:
    w = csv.DictWriter(g, COLUMNS); w.writeheader(); w.writerows(rows)
import collections
print(len(rows), "cells;", collections.Counter(r["verdict"] for r in rows), "flags", flags)
d = [float(r["referee_value"]) - float(r["printed_floor"]) for r in rows if r["printed_floor"] and r["referee_value"]]
print("mine - printed: least", min(d), "largest", max(d))
for r in rows: print(*[r[k] for k in ("instance", "printed_floor", "referee_value", "registered_now", "entropy_floor", "best_energy", "gap", "certificates", "floor_without_entropy_lines", "verdict")], sep=" | ")
