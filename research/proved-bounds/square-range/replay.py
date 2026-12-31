"""Proves the floors of the stored certificates again, from the integer tables up.

    python3 replay.py                       every certificate: J2_* on the cells 14, 16, 18, 20, 24, every_* at all momenta
    python3 replay.py J2_1-2 14 22          one certificate on these cells; a cell it was not made for costs a lift
    python3 replay.py every_1-2 every       one certificate at every real momentum: the floor then holds on every cell
                                            with sides of 14 or more and for the infinite lattice
"""
import os
import sys
import time
import relax
from certify import HERE, down, load, room, tables
from proof import everywhere, exact_floor, least, lifts, positive

GRID_POINTS = 400                                         # momenta per direction for the proof at all momenta


def floor(P, x, lam, L):
    """Floor on the L x L cell; blocks that are slightly negative there are lifted first."""
    assert L >= P.T.width, "a product of two operators would wrap around this cell"
    d = lifts(P, x, room(P, least(P, x, L)))
    return exact_floor(P, x, lam, d) if positive(P, x, d, L) else None


if __name__ == "__main__":
    folder, T = os.path.join(HERE, "certificates"), tables()
    names = [sys.argv[1]] if len(sys.argv) > 1 else sorted(f[:-4] for f in os.listdir(folder) if f.endswith(".npz"))
    for name in names:
        x, lam, J2, cells = load(os.path.join(folder, name + ".npz"))
        P = relax.Relaxation(T, (1, J2))
        for word in sys.argv[2:] or (cells + [24] if cells else ["every"]):
            start = time.time()
            if word == "every":
                low, where = everywhere(P, x, lam, GRID_POINTS), f"every cell of side {T.width} or more and the infinite lattice"
            else:
                low, where = floor(P, x, lam, int(word)), f"cell {word} x {word}"
            print(f"{name} J2 = {J2} {where}: floor {down(low) if low is not None else 'not proved'} ({time.time() - start:.0f} s)", flush=True)
