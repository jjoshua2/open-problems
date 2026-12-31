"""Find a floor on a named cluster and write its certificate.
usage: python3 run.py NAME SECONDS [ITERATIONS]      then: python3 check.py certificates/NAME.npz
       python3 run.py NAME polish ITERATIONS         improves L with X and T fixed
A second run of the same name continues from build/NAME.pkl."""
import os, pickle, sys, time
import numpy as np
import lattices, export
from search import Problem

plane = lambda *L: [[[a, 0], [0, a]] for a in L]
box = lambda *L: [[[a, 0, 0], [0, b, 0], [0, 0, c]] for a, b, c in L]
cube = lambda *L: [[[-a, a, a], [a, -a, a], [a, a, -a]] for a in L]        # cubic cells of 16 sites
# periodic cells of the benchmark, as rows of translations; the last one is 4 x 4 copies of the 36-site cell of side 2 sqrt 3
KAGOME = plane(6, 8, 10, 12, 14, 16, 18, 20, 24, 28) + [[[8, 8], [16, -8]]]
SHURIKEN = plane(4, 6, 8)
SHASTRY = plane(4, 5, 6, 7, 8, 9)
HONEYCOMB = plane(7)
PYROCHLORE = box((2, 2, 3), (2, 2, 4), (2, 2, 6), (3, 3, 3), (2, 4, 6), (4, 4, 4)) + cube(2, 3, 4)
NAMES = {}


def add(name, lattice, P, c, cells, T=.05, cold=.015):
    """T: first temperature, cold: the lowest one allowed."""
    NAMES[name] = lattice, [tuple(p) for p in P], [tuple(p) for p in c], cells, T, cold


K11 = [(0, -1), (1, -3), (1, -2), (1, -1), (1, 0), (2, -3), (2, -1), (3, -3), (3, -2), (3, -1), (4, -3)]     # five triangles round a hexagon
K14 = K11 + [(3, 0), (4, -1), (3, -4)]                                      # seven triangles
add("kagome11", "kagome", K11, [(1, 0)], KAGOME)
add("kagome14", "kagome", K14, [(1, 0)], KAGOME)
add("kagome16", "kagome", K14 + [(5, -3), (5, -4)], [(1, 0)], KAGOME)        # eight triangles
SQUARE = [(-1, -5), (-1, -3), (1, -5), (1, -3), (0, -2), (0, -6), (-2, -4), (2, -4)]                            # a square with its four triangles
TWO = SQUARE + [(3, -5), (3, -3), (4, -6), (5, -5), (4, -2), (5, -3)]        # two of them with a common tip, without the last tip (6, -4)
add("shuriken14", "shuriken", TWO, [(0, -2)], SHURIKEN)
P13 = [(0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0), (-1, 1, 2), (-1, 2, 1), (0, 2, 2), (2, -1, 1), (2, 0, 2), (1, -1, 2), (2, 1, -1), (1, 2, -1), (2, 2, 0)]
add("pyrochlore13", "pyrochlore", P13, [(0, 0, 0)], PYROCHLORE)              # a tetrahedron with three more on its other corners
RING = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1), (2, 0), (0, 2), (-2, 2), (-2, 0), (0, -2), (2, -2)]      # a hexagon with its six legs
for x, l in (("", "honeycomb"), ("_J2", "honeycomb:1/5")):
    add("honeycomb14" + x, l, RING + [(-1, 3), (-2, 3)], [(1, 0), (2, 0)], HONEYCOMB)
    add("honeycomb14b" + x, l, RING + [(-3, 1), (-3, 2)], [(1, 0), (2, 0)], HONEYCOMB)
S14 = [(0, 0), (1, 1), (-1, 1), (-1, 2), (0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (1, 4), (2, 1), (2, 2), (2, 3), (-1, 3)]
for J in (7, 8):
    add(f"shastry{J}_14b", f"shastry:{J}/10", S14, [(0, 0), (1, 1)], SHASTRY, cold=.005)
    add(f"shastry{J}_15", f"shastry:{J}/10", S14 + [(-2, 2)], [(0, 0), (1, 1)], SHASTRY, T=.02, cold=.005)


def main(name, sec, its):
    """sec None: only polish the stored solution."""
    lattice, P, c, cells, T, cold = NAMES[name]
    here = os.path.dirname(os.path.abspath(__file__))
    pkl, big = os.path.join(here, "build", name + ".pkl"), len(P) > 14
    p = Problem(lattices.get(lattice), [(P, c)], level=3, dt=np.float32 if big else np.float64)
    p.start(T)
    if os.path.exists(pkl): p.load(pkl)
    if sec is None: p.value = pickle.load(open(pkl, "rb"))["value"]
    else: p.run(sec, maxit=its, clip=1e-6 if big else 1e-7, tol=2e-4, save=pkl, m=6 if big else 8, cold=cold); p.save(pkl)
    export.round_X(p)
    v = p.refine(0, its if sec is None else 20, m=8 if big else 20) if sec is None or len(P) < 16 else float("nan")
    if sec is None: p.save(pkl)
    print(f"{name}: value {p.value:.7f}, certificate {v:.7f}, {export.export(p, lattice, cells, os.path.join(here, 'certificates', name + '.npz'))} bytes", flush=True)


if __name__ == "__main__":
    t = time.time()
    if sys.argv[2] == "polish": main(sys.argv[1], None, int(sys.argv[3]))
    else: main(sys.argv[1], float(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 60)
    print(round(time.time() - t), "s")
