"""Proves the floors of all listed cells from the stored certificates and writes floors.csv.

    python3 replay.py                          all cells of cells.csv, with the certificates of ../fermions as well
    python3 replay.py Hubbard/square_144       cells whose name starts so (nothing is written)

A certificate at (U, t') with density n gives  floor(U, t', n') = value + mu (n' - n) - lifts  on every cell whose sides are at
least its box, for every density n'. The ground-state energy of a cell with fixed particle numbers
- is concave in (U, t'), so a line between floors of the same cell is a floor (at U = 0 the exact energy is used);
- does not decrease with U;
- satisfies E(-U; a, b) = E(U; a, V - b) - U a on bipartite cells with t' = 0 (particle-hole map of one spin).
A cell with open edges has at least the energy per site of the torus with twice the open sides and the same density: mirrored copies of
its ground state, each with its spins turned at random, are a trial state for that torus in which hopping between the copies has mean zero.
"""
import csv
import glob
import itertools
import os
import re
import sys
from decimal import ROUND_FLOOR, Decimal
import certify
import proof
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def parse(name):
    """Sides, antiperiodic second direction, electrons per spin, U and t' of a registry name."""
    m = re.fullmatch(r"Hubbard/(square|rectangular-(\d+)x(\d+))_(\d+)_(P|PA|O|PO)_(\d+)_(-?\d+)(?:_t12_(-?[\d.]+))?", name)
    if not m:
        return None
    v = int(m[4])
    side = round(v**.5)
    shape = (int(m[2]), int(m[3])) if m[2] else (side, side)
    if shape[0] * shape[1] != v:
        return None
    # open directions are doubled: O both, PO the second one
    a, b = shape[0] * (1 + (m[5] == "O")), shape[1] * (1 + ("O" in m[5]))
    return (a, b, m[5] == "PA"), int(m[6]) * a * b // v, float(m[7]), float(m[8] or 0)


def free(cell, n, tp):
    """Energy per site without interaction, n electrons of each spin, rounded down."""
    a, b, anti = cell
    x, y = np.meshgrid(2 * np.pi * np.arange(a) / a, 2 * np.pi * (np.arange(b) + anti / 2) / b)
    e = np.sort((-2 * (np.cos(x) + np.cos(y)) - 4 * tp * np.cos(x) * np.cos(y)).ravel())
    return 2 * e[:n].sum() / (a * b) - 1e-12


def down(x, digits=6):
    return str(Decimal(float(x)).quantize(Decimal(1).scaleb(-digits), ROUND_FLOOR))


def fits(q, cell, density):
    """Whether a certificate with parameters q holds on this cell."""
    if q.get("side", 0):
        return cell == (q["side"], q["side"], False) and density == q["density"]
    return min(cell[:2]) >= max(q["odd"] + q["even"])


def best(cell, n, U, tp, certificates):
    """The best proved floor per site and the certificates behind it."""
    v = cell[0] * cell[1]
    if U < 0:
        if tp or cell[0] % 2 or cell[1] % 2:
            return None
        got = best(cell, v / 2, -U, tp, certificates)       # the map leaves v electrons in total
        return got and (got[0] + U * n / v - 1e-13, "particle-hole " + got[1])
    density = 2 * n / v
    use = {name: c for name, c in certificates.items() if fits(c.q, cell, density)}
    # start from the floors without lifts and prove those that are used, until all that are used are proved
    floors, proved = {name: c.value + c.lam[0] * (density - c.q["density"]) for name, c in use.items()}, set()
    while True:
        got = combine(cell, n, U, tp, [(c.q["U"], c.q["tp"], floors[name], name) for name, c in use.items()])
        todo = got and [name for name in got[1].split(" + ") if name in use and name not in proved]
        if not todo:
            return got
        for name in todo:
            floors[name] = use[name].floor(cell, density)[0]
            proved.add(name)


def combine(cell, n, U, tp, points):
    """The best floor at (U, t') from the points (U, t', floor, name)."""
    if not points:
        return None
    if n == int(n):
        points += [(0.0, s, free(cell, int(n), s), "free") for s in {tp} | {p[1] for p in points}]
    out = []
    for p in points:
        if p[1] == tp and p[0] <= U:
            out.append((p[2], p[3]))
    for p, r in itertools.combinations(points, 2):
        a, b = np.array([U - p[0], tp - p[1]]), np.array([r[0] - p[0], r[1] - p[1]])
        if not b.any():
            continue
        w = a @ b / (b @ b)
        if 0 <= w <= 1 and abs(a - w * b).max() < 1e-12:
            out.append((p[2] + w * (r[2] - p[2]) - 1e-12, f"{p[3]} + {r[3]}"))
    # triangles: (U, t') inside three points
    for t in itertools.combinations(points, 3):
        M = np.array([[1, 1, 1], [p[0] for p in t], [p[1] for p in t]])
        if abs(np.linalg.det(M)) < 1e-9:
            continue
        w = np.linalg.solve(M, [1, U, tp])
        if w.min() > 0:
            out.append((sum(x * p[2] for x, p in zip(w, t)) - 1e-11, " + ".join(p[3] for p in t)))
    return max(out) if out else None


HOLD = ("Hubbard/square_64_O_28_8", "Hubbard/rectangular-6x16_96_O_42_8", "Hubbard/square_36_P_12_4", "Hubbard/square_36_P_24_4")


def collection():
    """All certificates by name, those of ../fermions with the prefix fermions/."""
    out = {}
    for folder, prefix in (os.path.join(HERE, "certificates"), ""), (os.path.join(HERE, "..", "fermions", "certificates"), "fermions/"):
        for f in sorted(glob.glob(os.path.join(folder, "*.npz"))):
            if os.path.basename(f).startswith("raw_"):          # left by a search that is still running
                continue
            out[prefix + os.path.basename(f)[:-4]] = proof.Certificate(*certify.load(f))
    return out


if __name__ == "__main__":
    certificates = collection()
    for n, c in certificates.items():
        print(f"{n}: U={c.q['U']} t'={c.q['tp']} floor {down(c.value)} at density {c.q['density']}, slope {c.lam[0]:.4f}", flush=True)
    rows = []
    for r in csv.DictReader(open(os.path.join(HERE, "cells.csv"))):
        if not r["instance"].startswith(tuple(sys.argv[1:]) or "") or r["instance"] in HOLD or not parse(r["instance"]):
            continue                                            # square_50 is a tilted cell
        cell, n, U, tp = parse(r["instance"])
        got = best(cell, n, U, tp, certificates)
        if got:
            old = [float(r[k]) for k in ("registered", "entropy") if r[k]]
            new = float(down(got[0]))
            assert not r["best_energy"] or new <= float(r["best_energy"])
            gap = f"{(1 - new / float(r['best_energy'])) * (1 if float(r['best_energy']) > 0 else -1):.1%}" if r["best_energy"] else ""
            rows.append(dict(r, floor=down(got[0]), gap=gap, better="yes" if not old or new > max(old) else "no", certificates=got[1]))
            print(*rows[-1].values(), flush=True)
    for name, c in certificates.items():
        cells = {parse(r["instance"])[0] for r in rows if name in r["certificates"].replace("particle-hole ", "").split(" + ")}
        lost = [c.floor(cell, c.q["density"])[1] for cell in cells]
        print(f"{name}: used for {len(lost)} shapes of cells, {sum(x < 1e-6 for x in lost)} without a lift, the largest costs {max(lost, default=0):.1e} per site")
    if not sys.argv[1:]:
        with open(os.path.join(HERE, "floors.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, ["instance", "best_energy", "registered", "entropy", "floor", "gap", "better", "certificates"])
            w.writeheader()
            w.writerows(rows)
