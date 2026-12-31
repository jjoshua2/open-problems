"""Adds corners, edges and interior to floors for every open cell, carries floors of small periodic squares to larger
ones (REPORT.md, method 1), and writes floors.csv.

Inputs, all proved separately: certificates/corners.json (4x4 cell, total energy), certificates/floors.json (strips
and open squares, energy per site, written by certify.py) and ../squares/floors.csv (periodic squares, energy per site).
Sums are made with exact fractions of the decimal inputs and rounded down.

    python3 table.py
"""
import csv
import json
import os
from decimal import ROUND_FLOOR, Decimal
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
load = lambda name: json.load(open(os.path.join(HERE, name)))
HEISENBERG = (6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 36, 40, 44, 46, 48, 50, 52, 64, 96, 128)
# Floor of the infinite plain square lattice: LeftToSolve #277352, replayed for our registry (SQ-FOLD-EXT277352).
PLAIN = Fraction(-11887985106523, 17592186598610)
PATCH = {"3/5": "-0.526311", "7/10": "-0.564178", "4/5": "-0.627654"}      # ../magnets, 4x4 patches, any cell
NEAR_HALF = ("11/25", "9/20", "23/50", "12/25", "1/2")
PERIODIC = {12: NEAR_HALF[:4], 14: ("2/5", *NEAR_HALF), 16: NEAR_HALF, 18: ("2/5", *NEAR_HALF), 20: ("1/2",)}
J1J2 = {8: ("1/5", "1/2", "4/5"), 10: ("1/5", "3/10", "2/5", "1/2", "3/5", "7/10", "4/5"),
        12: ("1/5", "3/10", "2/5", "1/2", "3/5", "7/10", "4/5")}


def down(x, digits=7):
    return (Decimal(x.numerator) / Decimal(x.denominator)).quantize(Decimal(1).scaleb(-digits), ROUND_FLOOR)


def line(table, J2):
    """Value at J2, or the straight line between its neighbours: every lowest energy is concave in J2."""
    x = Fraction(J2)
    if x in table:
        return table[x]
    a, b = max((v for v in table if v < x), default=None), min((v for v in table if v > x), default=None)
    return None if a is None or b is None else ((b - x) * table[a] + (x - a) * table[b]) / (b - a)


def torus(J2, largest=99):
    """Best floor among the periodic squares up to a size. For 0 <= J2 <= 1/2 it holds for all larger even squares, and only there."""
    assert 0 <= Fraction(J2) <= Fraction(1, 2)
    found = []
    for r in csv.DictReader(open(os.path.join(HERE, "../squares/floors.csv"))):
        P, x = r["certificate"].removeprefix("square").split("_")
        if Fraction(x.replace("-", "/")) == Fraction(J2) and int(P) <= largest:
            found.append(Fraction(r["floor"]))
    return max(found, default=None)


def adds_up(L, J2, corners, strips):
    """Corner, edges and interior: 4x4 cell, strip of width 4, infinite lattice."""
    if J2 not in corners or Fraction(J2) > Fraction(1, 2):
        return None
    inside = torus(J2) if Fraction(J2) else PLAIN
    if inside is None:
        return None
    edge = {Fraction(k.split("_")[1].replace("-", "/")): 4 * Fraction(v) for k, v in strips.items() if k.startswith("strip4x")}
    edge = line(edge, J2)
    return edge and (Fraction(corners[J2]) + 2 * (L - 4) * edge + (L - 4)**2 * inside) / L**2


def tag(J2):
    v = Fraction(J2)
    return f"{v.numerator}-{v.denominator}"


def rows():
    corners, strips = load("certificates/corners.json"), load("certificates/floors.json")
    for L in HEISENBERG:
        yield f"Heisenberg/square_{L * L}_O", down(adds_up(L, "0", corners, strips)), "columns"
    for L, couplings in J1J2.items():
        found = {}
        for J2 in couplings:
            value, direct = adds_up(L, J2, corners, strips), strips.get(f"square{L}x{L}_{tag(J2)}")
            if value or direct:
                found[Fraction(J2)] = max((v, how) for v, how in ((value, "columns"), (direct and Fraction(direct), "sums of squares")) if v)
        for J2 in couplings:
            x = Fraction(J2)
            value, how = found.get(x, (line({x: v[0] for x, v in found.items()}, J2), "line in J2"))
            if value is None:       # E(H + H') >= E(H) + E(H'), with H' the diagonal bonds alone: two plain square lattices
                below = max(v for v in found if v < x)
                value, how = found[below][0] + (x - below) * PLAIN, "smaller J2 plus diagonal bonds"
            if value > Fraction(PATCH.get(J2, "-1")):
                yield f"J1J2/square_{L * L}_O_{float(Fraction(J2)):g}", down(value), how
    # open along 16, ring of 8: four columns of the strip, then 12 rings at the price of the 8 x 8 torus
    if "strip4x8_1-2" in strips:
        value = (32 * Fraction(strips["strip4x8_1-2"]) + 96 * torus("1/2", 8)) / 128
        yield "J1J2/rectangular-8x16_128_PO_0.5", down(value), "columns"
    for L, couplings in PERIODIC.items():
        for J2 in couplings:
            yield f"J1J2/square_{L * L}_P_{float(Fraction(J2)):g}", down(torus(J2, L)), "smaller periodic square"


if __name__ == "__main__":
    with open(os.path.join(HERE, "floors.csv"), "w", newline="") as f:
        out = csv.writer(f)
        out.writerow(("cell", "floor per site", "method"))
        for r in rows():
            out.writerow(r)
            print(*r)
