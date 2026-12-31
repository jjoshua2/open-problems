"""Floors for the benchmark cells from the floors of small cells, by the column inequality (REPORT.md).

    python3 table.py            prints the table and writes floors.csv

exact.txt: lines "W P openW openP h total ..." from exact.cpp. certificates/floors.json: floors per site of the sums of squares.
All arithmetic is exact in the printed decimals; results are rounded down.
"""
import csv
import json
import os
from fractions import Fraction as F
from math import isqrt

HERE = os.path.dirname(os.path.abspath(__file__))


def load():
    """floor[(W, P, closedW, closedP)][h] = largest proved floor of the total energy."""
    out = {}
    def put(key, h, e):
        d = out.setdefault(key, {})
        d[h] = max(d.get(h, e), e)
    for line in open(os.path.join(HERE, "exact.txt")):
        w, p, ow, op, h, e = line.split()[:6]
        for key in ((int(w), int(p), ow == "0", op == "0"), (int(p), int(w), op == "0", ow == "0")):
            put(key, F(h), F(e))
    path = os.path.join(HERE, "certificates", "floors.json")
    for name, floors in (json.load(open(path)) if os.path.exists(path) else {}).items():
        size, kind = name[:-2], name[-2:]
        w, p = map(int, size.split("x"))
        for h, e in floors.items():
            for key in ((w, p, kind[0] == "p", kind[1] == "p"), (p, w, kind[1] == "p", kind[0] == "p")):
                put(key, F(h), F(e) * w * p)
    return out


def at(cells, h):
    """Best floor at h of one quantity, with the cells behind it.

    cells: (name, {h: floor}) for every small cell that bounds the quantity. It is concave in h like every lowest energy, so the straight line
    between floors at two other fields is a floor too, also if they come from different cells."""
    top = {}
    for name, d in cells:
        for f, e in d.items():
            top[f] = max(top.get(f, (e, name)), (e, name))
    best = top.get(h)
    for a in top:
        for b in top:
            if a < h < b:
                line = (top[a][0] * (b - h) + top[b][0] * (h - a)) / (b - a)
                if best is None or line > best[0]:
                    best = line, f"line({top[a][1]} at {float(a)}, {top[b][1]} at {float(b)})"
    return best


def parts(T, h):
    """e per site, s(m) per column, corners; each with the cell it comes from."""
    e, s, c = [], {}, {}
    for (w, p, cw, cp), d in T.items():
        name = f"{w}x{p}{'po'[not cw]}{'po'[not cp]}"
        if cw and cp and w % 2 == p % 2 == 0 and min(w, p) >= 4:
            e.append((name, {f: v / (w * p) for f, v in d.items()}))
        if not cw and cp and p % 2 == 0 and p >= 4:
            s.setdefault(w, []).append((name, {f: v / p for f, v in d.items()}))
        if not cw and not cp:
            c.setdefault((w, p), []).append((name, d))
    found = lambda x: {k: at(v, h) for k, v in x.items() if at(v, h)}
    return at(e, h), found(s), found(c)


def open_square(T, h, L):
    """E(L x L) >= C(a, b) + (L - b) s(a) + (L - a) [s(m) + (L - m) e], a, b, m even."""
    e, s, c = parts(T, h)
    best = None
    for (a, b), (v, name) in c.items():
        if a % 2 or b % 2 or a not in s or max(a, b) > L:
            continue
        for m in s:
            if m % 2 or m > L:
                continue
            x = v + (L - b) * s[a][0] + (L - a) * (s[m][0] + (L - m) * e[0])
            best = max(best or (F(-10**9), ""), (x, " ".join([name, s[a][1], s[m][1], e[1]])))
    return best[0] / L**2, best[1]


def torus(T, h, L):
    """Largest floor per site among tori that are not larger, all sides even and at least 4."""
    assert L % 2 == 0
    return at([(f"{w}x{p}pp", {f: v / (w * p) for f, v in d.items()}) for (w, p, cw, cp), d in T.items()
               if cw and cp and w % 2 == p % 2 == 0 and 4 <= min(w, p) and max(w, p) <= L], h)


def down(x, digits=7):
    n = x * 10**digits
    n = n.numerator // n.denominator
    return f"{'-' if n < 0 else ''}{abs(n) // 10**digits}.{abs(n) % 10**digits:0{digits}d}"


if __name__ == "__main__":
    T = load()
    rows = [r for r in csv.DictReader(open(os.path.join(HERE, "cells.csv")))]
    out, table = [], []
    for r in rows:
        _, n, kind, h = r["instance"].split("/")[1].split("_")
        L = isqrt(int(n))
        value, how = (open_square if kind == "O" else torus)(T, F(h), L)
        new, old, best = down(value), F(r["registered"]), F(r["best_energy"])
        gap = lambda v: f"{float((best - v) / abs(best)) * 100:.3f}%"
        out.append(dict(instance=r["instance"], floor=new, registered=r["registered"], best_energy=r["best_energy"],
                        better=F(new) > old, from_cells=how))
        table.append(f"| {r['instance']} | {down(old)} | {new} | {down(best)} | {gap(old)} | {gap(F(new))} | {how} |")
        assert F(new) <= best, r
    with open(os.path.join(HERE, "floors.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, out[0].keys())
        w.writeheader(); w.writerows(out)
    print("| Cell | Old floor | New floor | Best energy | Old gap | New gap | Cells used (corner, strip, strip, interior) |\n|---|---:|---:|---:|---:|---:|---|")
    print("\n".join(table))
