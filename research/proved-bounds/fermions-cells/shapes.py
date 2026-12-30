"""Names, shapes and free energies of cells."""
import re
import numpy as np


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


