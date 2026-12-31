"""Proves the stored certificates again and writes the floors of all listed cells.

    python3 replay.py             every certificate (minutes each for 8 Hubbard or 10 t-J sites), then the table
    python3 replay.py U12 tj04    only these, then the table
    python3 replay.py table       only the table, from certificates/floors.json (written by the runs above)

One certificate gives  E0/V >= value + mu n  for every density n = N/V on every periodic or antiperiodic cell on which the sites
c, A, i(A) stay apart in all eight orientations.  Further steps (REPORT.md, steps 6 to 8):
- open edges: copies of the open patch tile a large torus, so E(open)/V has the same floor; in the t-J model the density term on the
  bonds between the copies adds (J / 8) sum_i m_i n_i^2 per patch, m_i = open edges at site i, with the least value for N electrons;
- E0 is concave in (U, t2) at fixed electron numbers and does not decrease with U: lines between points, also to exact energies at U = 0
  and to floors of ../fermions (column sums_of_squares of cells.csv) at other couplings of the same cell."""
import csv, glob, itertools, json, math, os, re, sys
from decimal import ROUND_FLOOR, Decimal
from fractions import Fraction as Fr
import numpy as np
import check

HERE = os.path.dirname(os.path.abspath(__file__))
STORE = os.path.join(HERE, "certificates", "floors.json")
TILTED = {18: [((3, 3), (3, -3))], 26: [((5, 1), (-1, 5))], 50: [((5, 5), (5, -5)), ((7, 1), (-1, 7))], 288: [((12, 12), (12, -12))]}      # square tori with V sites: all that exist
HELD = ("Hubbard/square_64_O_28_8", "Hubbard/rectangular-6x16_96_O_42_8", "Hubbard/square_36_P_12_4", "Hubbard/square_36_P_24_4", "tJ/square_64_P_h14_J0.2")


def down(x, digits=6): return str(Decimal(float(x)).quantize(Decimal(1).scaleb(-digits), ROUND_FLOOR))


def parse(name):
    """Model, parameters, electrons, boundary letters, sides of a benchmark name."""
    m = re.fullmatch(r"Hubbard/chain_(\d+)_O_(\d+)_([\d.]+)", name)
    if m: return "chain", (Fr(m[3]),), 2 * int(m[2]), "O", None, int(m[1])
    m = re.fullmatch(r"(Hubbard|tJ)/(?:square|rectangular-(\d+)x(\d+))_(\d+)_(P|PA|O|PO)_(?:h(\d+)_J([\d.]+)|(\d+)_(-?[\d.]+)(?:_t12_(-?[\d.]+))?)", name)
    if not m: return None
    V, side = int(m[4]), math.isqrt(int(m[4]))
    shape = (int(m[2]), int(m[3])) if m[2] else (side, side) if side * side == V else None
    if m[1] == "tJ": return "tj", (Fr("1/3") if m[7].startswith("0.3333") else Fr(m[7]),), V - int(m[6]), m[5], shape, V
    return "hubbard", (Fr(m[9]), Fr(m[10] or 0)), 2 * int(m[8]), m[5], shape, V


def fits(cert, shape, edges, V):
    """The sites of the cluster and of the image of A stay apart (open directions: copies of the patch make them as long as needed)."""
    if cert["kind"] == "chain": return edges == "O"
    if shape is None:
        if V not in TILTED or edges != "P": return False
        cells = TILTED[V]
    else: cells = [((shape[0] * (40 if edges == "O" else 1), 0), (0, shape[1] * (40 if "O" in edges else 1)))]
    return all(any(check.embeds(cert["lat"], rows, s) for s in cert["apart"]) for rows in cells)


def seams(J, N, shape, edges):
    """(J / 8) min sum m_i n_i^2 per patch, over densities 0 <= n_i <= 1 with sum N."""
    a, b = shape
    if edges == "O": m = [(x in (0, a - 1)) + (y in (0, b - 1)) for x in range(a) for y in range(b)]
    elif edges == "PO": m = [int(y in (0, b - 1)) for x in range(a) for y in range(b)]
    else: return 0.
    rest = N - m.count(0)
    if rest <= 0: return 0.
    low, high = 0., 4.                                       # n_i = min(1, t / m_i)
    for _ in range(100):
        t = (low + high) / 2
        low, high = (t, high) if sum(min(1., t / x) for x in m if x) < rest else (low, t)
    return float(J) / 8 * sum(x * min(1., low / x) ** 2 for x in m if x) * (1 - 1e-9)


def free(shape, edges, V, n, t2):
    """Energy per site without interaction, n electrons of each spin, rounded down.  Tilted tori: the least value over the tori with V sites."""
    if shape:
        a, b = shape
        grids = [np.meshgrid(2 * np.pi * np.arange(a) / a, 2 * np.pi * (np.arange(b) + (edges == "PA") / 2) / b)]
    else:                                                    # k with k.p and k.q in 2 pi Z for the translations p, q; one of each class modulo 2 pi
        grids = []
        for (px, py), (qx, qy) in TILTED[V]:
            D = abs(px * qy - py * qx)
            ks = sorted({((m * qy - k * py) % D, (k * px - m * qx) % D) for m in range(D) for k in range(D)})
            assert D == V == len(ks)
            grids.append(2 * np.pi * np.array(ks, float).T / D)
    return min(2 * np.sort((-2 * (np.cos(x) + np.cos(y)) - 4 * t2 * np.cos(x) * np.cos(y)).ravel())[:n].sum() / V for x, y in grids) - 1e-12


def table(certs, name, others):
    """Best floor of a cell and where it comes from.  others: floors of ../fermions for the same sites and electrons at other couplings, used only
    as end points of lines whose other end is one of our certificates."""
    kind, par, N, edges, shape, V = parse(name)
    pts = [(tuple(map(float, c["par"])), c["value"] + c["mu"] * N / V - 1e-12, k) for k, c in certs.items() if c["kind"] == kind and fits(c, shape, edges, V)]
    if kind in ("tj", "chain"):
        found = [(v + (seams(par[0], N, shape, edges) / V if shape and kind == "tj" else 0.), k) for p, v, k in pts if p == (float(par[0]),)]
        return max(found, default=None)
    U, t2 = map(float, par)
    if U < 0: return None
    if edges in ("P", "PA") and (shape or V in TILTED and edges == "P") and N % 2 == 0: pts += [((0., s), free(shape, edges, V, N // 2, s), "free") for s in {t2} | {p[0][1] for p in pts}]
    pts += [(p, v, "sums of squares") for p, v in others.get((edges, shape, N), [])]
    found = [(v, k) for (u, s), v, k in pts if s == t2 and u <= U and k in certs]
    for (p, v, k), (q, w, l) in itertools.combinations(pts, 2):
        if k not in certs and l not in certs: continue
        a, b = np.array([U - p[0], t2 - p[1]]), np.array([q[0] - p[0], q[1] - p[1]])
        if (b @ b) == 0: continue
        x = a @ b / (b @ b)
        if 0 < x < 1 and abs(a - x * b).max() < 1e-12: found.append((v + x * (w - v) - 1e-12, f"{k} + {l}"))
    return max(found, default=None)


if __name__ == "__main__":
    names = sorted(os.path.basename(f)[:-4] for f in glob.glob(os.path.join(HERE, "certificates", "*.npz")))
    store = json.load(open(STORE)) if os.path.exists(STORE) else {}
    for n in names if len(sys.argv) < 2 else [n for n in sys.argv[1:] if n != "table"]:
        value, mu, _, _ = check.check(os.path.join(HERE, "certificates", n + ".npz"), keep=os.path.join(HERE, "build", n + "_L.npz"))
        store[n] = value
        json.dump(store, open(STORE, "w"), indent=1)
    certs = {}
    for n in names:
        if n not in store: continue
        c = check.load(os.path.join(HERE, "certificates", n + ".npz"))
        kind, *par = c["model"]
        lat, _ = getattr(check.models, kind)(*(float(Fr(x)) for x in par))
        certs[n] = dict(kind=kind, par=[Fr(x) for x in par], value=store[n], mu=c["mu"], lat=lat, apart=check.geometry(c, lat)[1])
    cells, others, rows = list(csv.DictReader(open(os.path.join(HERE, "cells.csv")))), {}, []
    for r in cells:
        if r["sums_of_squares"]: k, par, N, edges, shape, V = parse(r["instance"]); others.setdefault((edges, shape, N), []).append((tuple(map(float, par)), float(r["sums_of_squares"])))
    opened = {r["instance"]: r for r in csv.DictReader(open(os.path.join(HERE, "open.csv"))) if r["floor"]} if os.path.exists(os.path.join(HERE, "open.csv")) else {}
    for r in cells:
        got = parse(r["instance"]) and table(certs, r["instance"], others)
        text = None
        if r["instance"] in opened:                                                          # floor of ../fermions for the torus with twice the open sides
            o = opened[r["instance"]]
            if not got or float(o["floor"]) > got[0]: got, text = (float(o["floor"]), f"../fermions {o['certificates']} on {o['torus']}"), o["floor"]
        if not got: continue
        old = max([float(r[k]) for k in ("registered", "sums_of_squares") if r[k]], default=None)
        best = float(r["best_energy"]) if r["best_energy"] else None
        rows.append(dict(r, floor=text or down(got[0]), gap=f"{100 * (best - got[0]) / abs(best):.1f}%" if best else "", better="yes" if old is None or got[0] > old else "no",
                         certificates=got[1], note="trial cell: hold back" if r["instance"] in HELD else ""))
        assert best is None or got[0] < best, r["instance"]
    with open(os.path.join(HERE, "floors.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, ["instance", "best_energy", "registered", "sums_of_squares", "floor", "gap", "better", "certificates", "note"]); w.writeheader(); w.writerows(rows)
    for r in rows:
        if r["better"] == "yes": print(f"{r['instance']:48s} best {r['best_energy'][:9]:9s} registered {r['registered'][:9]:9s} sums of squares {r['sums_of_squares'][:9]:9s} floor {r['floor']} {r['gap']:>6s}  {r['certificates']} {r['note']}")
    print(len(rows), "cells,", sum(r["better"] == "yes" for r in rows), "better than before")
