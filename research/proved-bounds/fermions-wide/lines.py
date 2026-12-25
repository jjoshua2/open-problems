"""Lines between certificates of this folder and those of ../entropy-fermions.

    python3 lines.py       writes lines.csv: cells that get a better floor from such a line than from either folder alone (2 minutes)

At fixed electron numbers E0 is concave in (U, t'), so on a straight line (or in a triangle) between floors of the same cell the interpolated value is a floor
(../fermions/REPORT.md).  replay.py uses this between the certificates here, those of ../fermions and the exact energy at U = 0.  Here the entropy
certificates of ../entropy-fermions with 7 and 8 Hubbard sites are further end points.  They prove E0/V >= value + mu n for every density on every
P or PA cell with sides of at least 5 sites, like the ones here.  Their last digits depend on the processor (up to 2e-6), so 1e-5 is taken off.
Only the certificates here with U >= 10 are read: at smaller U they are better than the entropy floors at both ends of every line that is needed."""
import csv
import functools
import glob
import json
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")              # many small matrices: more threads are slower, much slower on a busy machine
from fractions import Fraction
import numpy as np
import certify
import proof
import replay

HERE = os.path.dirname(os.path.abspath(__file__))
ENTROPY = os.path.join(HERE, "..", "entropy-fermions")


class Entropy:
    """value + mu n as an object that replay.best can use: the same names as in proof.Certificate."""

    def __init__(self, name, value):
        head = json.loads(str(np.load(os.path.join(ENTROPY, "certificates", name + ".npz"), allow_pickle=False)["head"]))
        kind, U, tp = head["model"]
        assert kind == "hubbard" and len(head["cluster"]) in (7, 8)
        self.q = dict(U=float(Fraction(U)), tp=float(Fraction(tp)), density=0.0, odd=[5], even=[5])
        self.lam, self.value = [head["mu"]], value - 1e-5

    def floor(self, cell, density):
        assert min(cell[:2]) >= 5
        return self.value + self.lam[0] * density - 1e-12, 0.0


def table(folder):
    return {r["instance"]: r for r in csv.DictReader(open(os.path.join(folder, "floors.csv")))}


if __name__ == "__main__":
    points = {os.path.basename(f)[:-4]: proof.Certificate(*certify.load(f)) for f in sorted(glob.glob(os.path.join(HERE, "certificates", "mid_U1*.npz")))}
    for c in points.values():
        c.floor = functools.lru_cache(None)(c.floor)           # the same few cells and densities again and again
    for name, value in json.load(open(os.path.join(ENTROPY, "certificates", "floors.json"))).items():
        if name.startswith("U"):
            points["entropy-fermions/" + name] = Entropy(name, value)
    here, there, rows = table(HERE), table(ENTROPY), []
    for r in csv.DictReader(open(os.path.join(HERE, "cells.csv"))):
        name = r["instance"]
        if name in replay.HOLD or not replay.parse(name):
            continue
        cell, n, U, tp = replay.parse(name)
        if U < 10:
            continue
        got = replay.best(cell, n, U, tp, points)
        old = [float(x) for x in (here.get(name, {}).get("floor"), there.get(name, {}).get("floor")) if x]
        new = replay.down(got[0])
        if "entropy-fermions/" not in got[1] or "mid_" not in got[1] or float(new) <= max(old):
            continue
        assert not r["best_energy"] or float(new) <= float(r["best_energy"])
        gap = f"{100 * (float(r['best_energy']) - float(new)) / abs(float(r['best_energy'])):.1f}%" if r["best_energy"] else ""
        rows.append(dict(instance=name, best_energy=r["best_energy"], before=max(old), floor=new, gap=gap, certificates=got[1]))
        print(*rows[-1].values(), flush=True)
    with open(os.path.join(HERE, "lines.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, ["instance", "best_energy", "before", "floor", "gap", "certificates"])
        w.writeheader()
        w.writerows(rows)
    print(len(rows), "cells")
