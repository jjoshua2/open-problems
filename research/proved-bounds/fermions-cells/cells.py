"""Best proved floor of every cell of cells.csv from floors/*.json; writes floors.csv.  python3 cells.py [prefix]

- One certificate gives value + mu (n - density) - lost on its shape. E0/V at fixed particle numbers is concave in (U, t'), so lines and triangles between
  floors of one cell are floors (at U = 0 the exact energy is used), and it does not decrease with U.
- E(-U; a, b) = E(U; a, V - b) - U a on bipartite cells with t' = 0.
- A cell with open edges has at least the energy per site of the torus with twice the open sides and the same density (mirrored copies, spins turned at random)."""
import csv
import glob
import json
import os
import sys
from fractions import Fraction
import replay
from shapes import parse

HERE = os.path.dirname(os.path.abspath(__file__))
HOLD = replay.HOLD
DATA = {os.path.basename(f)[:-5]: json.load(open(f)) for f in sorted(glob.glob(os.path.join(HERE, "floors", "*.json")))}


def best(cell, n, U, tp, use=DATA):
    a, b, anti = cell
    v = a * b
    if U < 0:
        got = None if tp or a % 2 or b % 2 else best(cell, v / 2, -U, tp, use)
        return got and (got[0] + U * n / v - 1e-13, "particle-hole " + got[1])
    shape, points = f"{a}x{b}{'A' if anti else ''}", []
    for name, d in use.items():
        if shape in d["lost"] and ("cell" not in d or (abs(d["density"] * v - 2 * n) < 1e-9 and not anti)):
            points.append((float(d["U"]), float(d["tp"]), d["value"] + (0 if "cell" in d else d["mu"] * (2 * n / v - d["density"])) - d["lost"][shape] - 1e-12, name))
    return replay.combine(cell, n, U, tp, points)


if __name__ == "__main__":
    rows = []
    for r in csv.DictReader(open(os.path.join(HERE, "cells.csv"))):
        if r["instance"] in HOLD or not r["instance"].startswith(tuple(sys.argv[1:]) or ""):
            continue
        got = best(*parse(r["instance"]))
        if got:
            new, e = float(replay.down(got[0])), float(r["best_energy"] or 0)
            assert not e or new <= e, r
            rows.append(dict(r, floor=replay.down(got[0]), gap=f"{(e - new) / abs(e):.1%}" if e else "", old_gap=f"{(e - float(r['registered'])) / abs(e):.1%}" if e and r["registered"] else "",
                             better="yes" if not r["registered"] or new > float(r["registered"]) + 1e-6 else "no", certificates=got[1]))
    if not sys.argv[1:]:
        with open(os.path.join(HERE, "floors.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    for r in rows:
        if r["better"] == "yes" or sys.argv[1:]:
            print(*r.values())
    print(sum(r["better"] == "yes" for r in rows), "of", len(rows), "better")
