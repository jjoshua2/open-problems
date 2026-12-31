"""Floors of the tilted cells with 50 and 288 sites, which replay.py leaves out.

    python3 tilted.py       writes tilted.csv (2 minutes)

A tilted cell has the translations p and q (listed below: for 50 sites both square tori with this number of sites, the floor is the smaller one).
A box of 5 by 5 sites fits on it: no translation has both components below 5 in size.  So the certificates hold as on the other cells, and only the momenta at
which Z(k) has to be positive differ.  Lines to the exact energy at U = 0 and between two certificates as in replay.py."""
import csv
import itertools
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")              # many small matrices: more threads are slower
import re
import numpy as np
import certify
import proof
import replay

HERE = os.path.dirname(os.path.abspath(__file__))
TORI = {50: [((5, 5), (5, -5)), ((7, 1), (-1, 7))], 288: [((12, 12), (12, -12))]}
CELLS = "Hubbard/square_288_P_120_2", "Hubbard/square_288_P_120_4", "Hubbard/square_288_P_120_6", "Hubbard/square_50_P_21_8"
NAMES = "mid_U4_n0875", "mid_U8_n0875"


def momenta(p, q):
    """All momenta k with k.p and k.q whole turns, as fractions of a turn."""
    D = abs(p[0] * q[1] - p[1] * q[0])
    ks = {((m * q[1] - k * p[1]) % D, (k * p[0] - m * q[0]) % D) for m in range(D) for k in range(D)}
    assert len(ks) == D
    return [(x / D, y / D) for x, y in sorted(ks)]


def star(k):
    """The representative of a momentum under the eight symmetries of the square that proof.momenta uses."""
    return tuple(sorted(min(x, 1 - x) for x in k))


def floor(c, ks, density):
    """proof.Certificate.floor for a list of momenta."""
    lost = sum(w * max(c.lift(a, k) for k in {star(k) for k in ks}) for a, w in enumerate(c.cost))
    return c.value + c.lam[0] * (density - c.q["density"]) - 1e-13 * abs(c.lam[0]) - 1.001 * lost


if __name__ == "__main__":
    certificates = {n: proof.Certificate(*certify.load(n)) for n in NAMES}
    energies = {r["instance"]: r["best_energy"] for r in csv.DictReader(open(os.path.join(HERE, "cells.csv")))}
    rows = []
    for name in CELLS:
        V, n, U = map(int, re.fullmatch(r"Hubbard/square_(\d+)_P_(\d+)_(\d+)", name).groups())
        found = []
        for p, q in TORI[V]:
            assert all(max(abs(i * p[0] + j * q[0]), abs(i * p[1] + j * q[1])) >= 5 for i, j in itertools.product(range(-9, 10), repeat=2) if (i, j) != (0, 0))
            ks = momenta(p, q)
            free = 2 * sum(sorted(-2 * (np.cos(2 * np.pi * x) + np.cos(2 * np.pi * y)) for x, y in ks)[:n]) / V - 1e-12
            points = [(0.0, free, "free")] + [(c.q["U"], floor(c, ks, 2 * n / V), k) for k, c in certificates.items()]
            here = [(v, k) for u, v, k in points if u <= U]
            for (u, v, k), (w, x, l) in itertools.combinations(points, 2):
                if u < U < w:
                    here.append((v + (U - u) / (w - u) * (x - v) - 1e-12, f"{k} + {l}"))
            found.append(max(here))
        got = min(found)
        best = energies[name]
        rows.append(dict(instance=name, best_energy=best, floor=replay.down(got[0]), gap=f"{100 * (float(best) - got[0]) / abs(float(best)):.1f}%", certificates=got[1]))
        assert got[0] < float(best)
        print(*rows[-1].values(), flush=True)
    with open(os.path.join(HERE, "tilted.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, ["instance", "best_energy", "floor", "gap", "certificates"])
        w.writeheader()
        w.writerows(rows)
