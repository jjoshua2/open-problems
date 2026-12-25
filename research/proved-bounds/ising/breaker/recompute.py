"""The table from the referee's own formula, in exact fractions.   python3 recompute.py

(1) from the author's stored cells (exact.txt, floors.json): must give floors.csv digit for digit, rounded down.
(2) from the referee's own cells (ed24.json: own Lanczos and own positive vectors) and own certificate floors (logs/verify_*.log): must not be below floors.csv.

open L x L:  E >= C(a, b) + (L - b) s(a) + (L - a) [s(m) + (L - m) e],  a, b, m even and <= L;   s(a) = energy per column of an open strip of a rows,
bounded by rings of P = 4, 6 columns;  e = energy per site of the infinite lattice, bounded by even tori with sides >= 4;  torus L x L: smaller even tori.
Each bounded quantity is concave in h, so a straight line between two of its own floors is a floor."""
import csv, itertools, json, math, os, re
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
UP = os.path.dirname(HERE)


def author():
    s, e, c = {}, {}, {}
    for l in open(f"{UP}/exact.txt"):
        w, p, ow, op, h, low = l.split()[:6]
        w, p, h, low = int(w), int(p), F(h), F(low)
        put(s, e, c, w, p, ow == "0", op == "0", h, low)
    for h, v in json.load(open(f"{UP}/certificates/floors.json"))["8x8pp"].items():
        e.setdefault((8, 8), {})[F(h)] = F(v)
    return s, e, c


def put(s, e, c, w, p, rw, rp, h, low):
    if rw and rp: e.setdefault((w, p), {})[h] = low / (w * p)
    elif rp: s.setdefault((w, p), {})[h] = low / p            # open width w, ring of p columns
    elif rw: s.setdefault((p, w), {})[h] = low / w
    else: c.setdefault((w, p), {})[h] = low; c.setdefault((p, w), {})[h] = low


def own():
    s, e, c = {}, {}, {}
    for l in open("/tmp/ising_ref/mine/ed24.json"):
        r = json.loads(l)
        put(s, e, c, r["W"], r["P"], bool(r["ringW"]), bool(r["ringP"]), F(r["h"]), F(r["floor"]) - F(1, 10**9))
    for h in ("3", "3.05"):
        t = open(f"{HERE}/logs/verify_{h}.log").read()
        e.setdefault((8, 8), {})[F(h)] = F(re.search(r"OWN FLOOR h=[\d.]+: (-[\d.]+)", t)[1]) - F(1, 10**9)
    return s, e, c


def best(tables, h):
    """Largest of the floors at h and of all lines between two fields around it, for ONE quantity (all tables bound the same one)."""
    pts = [(f, v) for t in tables for f, v in t.items()]
    out = [v for f, v in pts if f == h]
    out += [(v * (g - h) + w * (h - f)) / (g - f) for (f, v), (g, w) in itertools.product(pts, pts) if f < h < g]
    return max(out)


def floor(data, L, kind, h):
    s, e, c = data
    if kind == "P": return best([t for (w, p), t in e.items() if max(w, p) <= L and w % 2 == p % 2 == 0 and min(w, p) >= 4], h)
    inf = best([t for (w, p), t in e.items() if w % 2 == p % 2 == 0 and min(w, p) >= 4], h)
    strip = {}
    for w in {w for w, p in s}:
        ts = [t for (v, p), t in s.items() if v == w and p % 2 == 0 and p >= 4]
        try: strip[w] = best(ts, h)
        except ValueError: pass
    out = []
    for (a, b), t in c.items():
        try: C = best([t], h)
        except ValueError: continue
        for m in strip:
            if a in strip and a % 2 == b % 2 == m % 2 == 0 and max(a, b, m) <= L:
                out.append(C + (L - b) * strip[a] + (L - a) * (strip[m] + (L - m) * inf))
    return max(out) / L**2


if __name__ == "__main__":
    A, B = author(), own()
    rows = list(csv.DictReader(open(f"{UP}/floors.csv")))
    assert len(rows) == 24
    wrong = below = 0
    print(f"{'cell':26s} {'claimed':>11s} {'formula, his cells':>19s} {'formula, my cells':>18s} {'best energy':>12s}")
    out = []
    for r in rows:
        _, n, kind, h = r["instance"].split("/")[1].split("_")
        L = math.isqrt(int(n)); assert L * L == int(n)
        v, claim = floor(A, L, kind, F(h)), F(r["floor"])
        try: w = floor(B, L, kind, F(h))
        except (ValueError, KeyError): w = None
        down = F(math.floor(v * 10**7), 10**7)
        ok = down == claim and claim <= v and claim < F(r["best_energy"]) and claim > F(r["registered"])
        wrong += not ok
        below += w is None or w < claim
        print(f"{r['instance']:26s} {r['floor']:>11s} {float(v):19.10f} {float(w) if w else float('nan'):18.10f} {float(F(r['best_energy'])):12.7f} {'ok' if ok else 'WRONG'} {'' if w and w >= claim else 'MY CELLS LOWER OR MISSING'}")
        out.append((r["instance"], "register" if ok and w and w >= claim else "do not register", r["floor"]))
    print("rows that differ from floors.csv:", wrong, "; rows where my own cells give less:", below)
    with open(f"{HERE}/verdict.csv", "w") as f:
        f.write("instance,verdict,floor\n" + "".join(",".join(x) + "\n" for x in out))
