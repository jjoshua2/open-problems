"""Best floor for every square J1-J2 cell of the benchmark from all certificates of ../squares, ../square-range, ../open-squares and
this folder. Writes cells.csv. Exact fractions of the listed decimals, rounded down.

1. A certificate proves its own cell.
2. For J2 <= 1/2 a floor of a periodic square also holds on every larger even square and on the infinite lattice (mirror
   argument, ../open-squares/REPORT.md, method 1).
3. The lowest energy of one cell is concave in J2: the straight line between two of its floors is a floor.
4. Open cells for J2 <= 1/2: corners, edges and interior add up (../open-squares/table.py); the interior is the best floor of 2.

    python3 table.py
"""
import csv
import importlib.util
import os
import re
from decimal import ROUND_FLOOR, Decimal
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
HALF = Fraction(1, 2)
SIDES = 8, 10, 12, 14, 16, 18, 20
PLAIN = 16, 18, 20, 22, 24, 26, 28, 30, 32, 36, 40, 44, 48, 52, 56, 60, 64, 72, 80, 88, 96      # sides of the larger periodic cells at J2 = 0
# ../square-range: one certificate per coupling, proved on each cell of these sides
RANGE = [(L, Fraction(11, 20), "-0.5039504") for L in (14, 16, 18)] + [(L, Fraction(3, 5), "-0.5091575") for L in (14, 16, 18)]
HELD = {(8, Fraction(3, 5))}                 # this cell is part of a trial of the project; its row waits until the trial ends
WANTED = {8: "0 1/10 1/5 3/10 2/5 9/20 12/25 1/2 13/25 11/20 13/20 7/10 4/5 9/10 1",
          10: "0 1/10 1/5 3/10 2/5 11/25 9/20 23/50 12/25 1/2 11/20 3/5 13/20 7/10 4/5 9/10 1 6/5 3/2",
          12: "0 11/25 9/20 23/50 12/25 1/2 13/25 11/20 3/5", 14: "0 2/5 11/25 9/20 23/50 12/25 1/2 11/20 3/5",
          16: "11/25 9/20 23/50 12/25 1/2 13/25 11/20 3/5", 18: "2/5 11/25 9/20 23/50 12/25 1/2 11/20 3/5", 20: "1/2"}


def down(x, digits=8):
    return (Decimal(x.numerator) / Decimal(x.denominator)).quantize(Decimal(1).scaleb(-digits), ROUND_FLOOR)


def certificates():
    """(side, J2, floor, name) of every periodic square with a certificate."""
    for folder in ("squares-wide", "squares"):
        for r in csv.DictReader(open(os.path.join(HERE, "..", folder, "floors.csv"))):
            L, p, q = map(int, re.fullmatch(r"square(\d+)_(\d+)-(\d+)", r["certificate"]).groups())
            yield L, Fraction(p, q), Fraction(r["floor"]), f"{folder}/{r['certificate']}"
    for L, J2, floor in RANGE:
        yield L, J2, Fraction(floor), f"square-range/J2_{J2.numerator}-{J2.denominator}"


def known():
    """For every side: J2 -> (floor, where from), rules 1 and 2."""
    out = {L: {} for L in SIDES}
    for L, J2, floor, name in certificates():
        if (L, J2) in HELD:
            continue
        for P in SIDES:
            if P == L or (P > L and J2 <= HALF):
                if J2 not in out[P] or floor > out[P][J2][0]:
                    out[P][J2] = floor, name + ("" if P == L else f", smaller square {L}x{L}")
    return out


def best(points, J2):
    """Rule 3 on top: the best of the floor at J2 and all lines between two others."""
    found = [points[J2]] if J2 in points else []
    for a in points:
        for b in points:
            if a < J2 < b:
                t = (J2 - a) / (b - a)
                found.append(((1 - t) * points[a][0] + t * points[b][0], f"line in J2 from {points[a][1]} to {points[b][1]}"))
    return max(found, default=None)


def open_cells(inside):
    """The table of ../open-squares with better interiors: `inside(J2, largest side)` replaces its floor of a periodic square."""
    spec = importlib.util.spec_from_file_location("open_table", os.path.join(HERE, "../open-squares/table.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    m.torus = lambda J2, largest=99: inside(Fraction(J2), largest)
    m.PLAIN = max(m.PLAIN, inside(Fraction(0), 99))        # the plain infinite lattice: Left to Solve #277352, or our 10 x 10 cell
    for cell, floor, how in m.rows():
        if "_P_" not in cell:
            yield cell, floor, how


if __name__ == "__main__":
    K = known()

    def inside(J2, largest):
        return best(K[min(largest, SIDES[-1])], J2)[0] if J2 <= HALF else None      # no use of mirrors beyond 1/2

    with open(os.path.join(HERE, "cells.csv"), "w", newline="") as f:
        out = csv.writer(f)
        out.writerow(("cell", "floor per site", "method"))
        for L in SIDES:
            for J2 in map(Fraction, WANTED[L].split()):
                floor, how = best(K[L], J2)
                cell = f"J1J2/square_{L * L}_P_{float(J2):g}" if J2 else f"Heisenberg/square_{L * L}_P"
                out.writerow((cell, down(floor), how))
        for L in PLAIN:
            floor, how = best(K[SIDES[-1]], Fraction(0))
            out.writerow((f"Heisenberg/square_{L * L}_P", down(floor), how))
        for row in open_cells(inside):
            out.writerow(row)
    for row in csv.reader(open(os.path.join(HERE, "cells.csv"))):
        print(*row, sep="  ")
