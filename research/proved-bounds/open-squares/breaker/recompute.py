"""Every number of ../floors.csv again, from the stored inputs and my own derivation of the formulas, in exact fractions.

    python3 recompute.py

Inputs: ../certificates/corners.json (4x4 open, total), ../certificates/floors.json (per site), ../../squares/floors.csv (tori,
per site), the external floor of the infinite plain lattice. The method column of floors.csv is not used: for each cell I list
every route that my proof allows and take the best one. Best energies come from the project's progress table.
"""
import csv, json, math, os, re, sys
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
up = lambda *p: os.path.join(HERE, "..", *p)
corner = {F(k): F(repr(v)) for k, v in json.load(open(up("certificates", "corners.json"))).items()}
strip, direct, torus = {}, {}, {}
for k, v in json.load(open(up("certificates", "floors.json"))).items():
    kind, a, b, p, q = re.fullmatch(r"(strip|square)(\d+)x(\d+)_(\d+)-(\d+)", k).groups()
    if kind == "strip":
        assert (a, b) == ("4", "8")
        strip[F(int(p), int(q))] = F(v)                     # width 4 open, ring of 8, per site
    else:
        direct[int(a), F(int(p), int(q))] = F(v)
for r in csv.DictReader(open(up("..", "squares", "floors.csv"))):
    P, p, q = re.fullmatch(r"square(\d+)_(\d+)-(\d+)", r["certificate"]).groups()
    torus[int(P), F(int(p), int(q))] = F(r["floor"])
PLAIN = F(-11887985106523, 17592186598610)
HALF = F(1, 2)


def between(table, x):
    """Straight line between proved couplings; allowed because every lowest energy is concave in J2."""
    if x in table: return table[x]
    lo, hi = [v for v in table if v < x], [v for v in table if v > x]
    if not lo or not hi: return None
    a, b = max(lo), min(hi)
    return ((b - x) * table[a] + (x - a) * table[b]) / (b - a)


def bulk(x, largest=10**9):
    """Floor of the energy per site of every even torus of at least `largest` sites across and of the infinite lattice; x <= 1/2."""
    assert x <= HALF
    return max([v for (P, y), v in torus.items() if y == x and P <= largest] + ([PLAIN] if x == 0 and largest == 10**9 else []))


def corner_edge_bulk(L, x):
    assert L % 2 == 0 and L >= 4 and x <= HALF
    edge = 4 * between(strip, x)                            # per column of the infinite strip of width 4
    return (corner[x] + 2 * (L - 4) * edge + (L - 4)**2 * bulk(x)) / L**2


def open_square(L, x):
    """All routes for an open L x L cell."""
    known = {}
    for y in {F(0), F(1, 5), F(3, 10), F(2, 5), HALF} | {y for n, y in direct if n == L}:
        c = [corner_edge_bulk(L, y)] if y <= HALF else []
        if (L, y) in direct: c.append(direct[L, y])
        known[y] = max(c)
    routes = {}
    if x in known: routes["direct"] = known[x]
    lo, hi = [y for y in known if y < x], [y for y in known if y > x]
    if lo and hi: routes["line"] = between({y: v for y, v in known.items() if y != x}, x)
    if lo: routes["add diagonals"] = max(known[y] + (x - y) * PLAIN for y in lo)
    return routes


def down7(x):
    return F(math.floor(x * 10**7), 10**7)


best = {}
if os.path.exists("/tmp/progress.csv"):
    for r in csv.DictReader(open("/tmp/progress.csv")):
        e = [float(x) for x in (r["listed_energy"], r["our_energy"]) if x]
        if e: best[r["instance_id"]] = min(e)
bad, n = [], 0
for r in csv.DictReader(open(up("floors.csv"))):
    cell, floor = r["cell"], F(r["floor per site"])
    m = re.fullmatch(r"(Heisenberg|J1J2)/(square|rectangular-8x16)_(\d+)_(O|P|PO)(?:_([\d.]+))?", cell)
    model, shape, N, bc, x = m.groups()
    x, N = F(x or 0), int(N)
    if shape != "square":
        value = {"columns": (32 * strip[HALF] + 96 * bulk(HALF, 8)) / 128}
        assert bc == "PO" and x == HALF
    else:
        L = math.isqrt(N); assert L * L == N
        value = open_square(L, x) if bc == "O" else {"smaller torus": bulk(x, L)}
    top = max(value.values())
    how = max(value, key=value.get)
    ok = down7(top) == floor
    e = best.get(cell)
    n += 1
    note = "" if e is None else f"best energy {e:.7f} gap {100 * (e - float(floor)) / abs(e):.2f}%"
    if e is not None and e <= floor: bad.append((cell, "above the best energy"))
    if not ok: bad.append((cell, "differs", float(floor), float(top)))
    print(f"{cell:42s} table {float(floor):.7f} mine {float(top):.10f} {how:14s} {'equal' if ok else 'DIFFERS'} {note}")
print(n, "rows; problems:", bad or "none")
print("corners against my own exact energies:")
E = json.load(open(os.path.join(HERE, "ed.json")))
for x, v in sorted(corner.items()):
    k = f"4x4 J2={float(x)} col=open row=open"
    if k in E: print(f"  J2 = {x}: proved {float(v):.9f}, exact {E[k]:.9f}, difference {E[k] - float(v):.1e}")
