"""The 16-site kagome certificate of the triangular-magnet thread, checked against this folder's geometry code and the benchmark's cells.

Its cluster, the spin c, the two overlap maps, the mirror and the bond weights are read from its run.py and tested twice:
  1  geometry() of check.py: cluster, entropy condition, overlaps and bond weights on the infinite lattice, and the cells on which the
     cluster and its image stay apart in every orientation (exact integers);
  2  breaker/cells.py: every periodic cell built bond by bond from the benchmark's definition, with its own symmetry group.
The floor itself comes from that run.py (6 minutes, 1.7 GB); nothing here proves it again.

    git show 9b8345221dedc155b8c21d57b4eb78d04e0bdaf5:research/triangular-bounds/kagome/run.py > /tmp/kagome/run.py
    python3 kagome_cells.py /tmp/kagome/run.py
"""
import importlib.util
import json
import os
import sys
import tempfile
import numpy as np
import check
from run import KAGOME

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


if __name__ == "__main__":
    other = load("other", sys.argv[1])
    assert other.geometry_ok()
    mine = json.loads(str(np.load(os.path.join(HERE, "certificates/kagome16.npz"), allow_pickle=False)["head"]))
    P, c = other.SITES, other.SITES[-1:]
    same = {tuple(p) for p in mine["clusters"][0][0]} == set(P) and [tuple(p) for p in mine["clusters"][0][1]] == c
    print("same 16 sites and the same c as kagome16:", same)
    maps = [(R, [h(p) for p in R]) for R, h in other.OVERLAPS]
    maps.append((P, [other.mirror(p) for p in P]))          # the average over the mirror needs this map to be a symmetry too
    head = dict(lattice="kagome", clusters=[(P, c)], overlaps=[(0, 0, R, Q) for R, Q in maps], cells=KAGOME,
                weights=[[(p, q, str(x)) for p, q, x in other.bonds()]])
    lat, H, cells = check.geometry(head)
    print("cells of the benchmark with room for the cluster:", sorted(n for n, _ in cells), "of", len(KAGOME))
    breaker = load("cells", os.path.join(HERE, "breaker/cells.py"))
    with tempfile.TemporaryDirectory() as d:
        np.savez(os.path.join(d, "other.npz"), head=np.array(json.dumps(head)))
        breaker.CERT = d + "/"
        ok = [breaker.test(name, "other.npz", kind, ext, J) for name, _, kind, ext, J in breaker.CASES if kind == "kagome"]
    assert same and len(cells) == len(KAGOME) and all(ok)
    print("OK")
