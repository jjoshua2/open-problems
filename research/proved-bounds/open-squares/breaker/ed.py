"""Exact energies of small J1-J2 cells (my own Lanczos, ed.cpp) and every inequality of the column argument.

    python3 ed.py            runs all cells below, stores energies in ed.json, prints the smallest slack of each family
Cells are L x M: the column has L sites (open or ring), M columns stand side by side (open or ring). J1 = 1.
"""
import ctypes, itertools, json, os, sys, time
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
LIB = ctypes.CDLL(os.path.join(HERE, "build", "ed.so"))
LIB.ground.restype = ctypes.c_double


def cell(L, M, J2, ring_col, ring_row):
    """Bond list from the definition: every unordered pair of sites at displacement (0,1),(1,0) or (1,+-1), each once."""
    bonds = {}
    for m, l in itertools.product(range(M), range(L)):
        for dm, dl, J in ((0, 1, 1.0), (1, 0, 1.0), (1, 1, J2), (1, -1, J2)):
            a, b = m + dm, l + dl
            if ring_row: a %= M
            if ring_col: b %= L
            if not (0 <= a < M and 0 <= b < L) or J == 0:
                continue
            p, q = m * L + l, a * L + b
            assert p != q
            key = (min(p, q), max(p, q))
            assert key not in bonds, "a pair of sites is joined twice"
            bonds[key] = J
    return [(a, b, J) for (a, b), J in bonds.items()]


def ground(n, bonds, most=400, tol=1e-11):
    a = np.array([b[0] for b in bonds], np.int32); b = np.array([x[1] for x in bonds], np.int32)
    J = np.array([x[2] for x in bonds], float)
    p = lambda x: x.ctypes.data_as(ctypes.c_void_p)
    return LIB.ground(n, len(J), p(a), p(b), p(J), most, ctypes.c_double(tol), n // 2)


STORE = os.path.join(HERE, "ed.json")
E = json.load(open(STORE)) if os.path.exists(STORE) else {}


def energy(L, M, J2, rc, rr):
    k = f"{L}x{M} J2={J2} col={'ring' if rc else 'open'} row={'ring' if rr else 'open'}"
    if k not in E:
        t = time.time()
        E[k] = ground(L * M, cell(L, M, J2, rc, rr))
        json.dump(E, open(STORE, "w"), indent=0)
        print(k, f"{E[k]:.9f}  per site {E[k] / (L * M):.7f}  ({time.time() - t:.0f} s)", flush=True)
    return E[k]


if __name__ == "__main__":
    most = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    J2s = [float(x) for x in sys.argv[2:]] or [0.0, 0.3, 0.5, 0.6, 1.0]
    for J2 in J2s:
        worst = {}
        def note(kind, name, slack):
            if kind not in worst or slack < worst[kind][0]: worst[kind] = (slack, name)
        for rc in (False, True):
            for L in ((2, 3, 4, 5, 6) if not rc else (4, 6)):
                top = most // L
                f = {M: energy(L, M, J2, rc, False) for M in range(1, top + 1) if L * M > 1}
                g = {P: energy(L, P, J2, rc, True) for P in range(4, top + 1, 2)}
                col = "ring" if rc else "open"
                for a in range(1, top):
                    for b in range(a + 1, top // 2 + 1):
                        note(f"open {col}", f"L={L} {a}+{b}", f[a + b] - (f[2 * a] + f[2 * b]) / 2)
                for a in range(2, top, 1):
                    for b in range(a + 1, top // 2 + 1):
                        if (a + b) % 2 == 0: note(f"rings {col}", f"L={L} {a}+{b}", g[a + b] - (g[2 * a] + g[2 * b]) / 2)
                for n in range(2, top // 2 + 1, 2):
                    note(f"open from ring {col}", f"L={L} n={n}", f[2 * n] - f[n] - g[2 * n] / 2)
                for P in g:
                    for M in f:                            # g(P)/P <= s <= f(M)/M
                        note(f"ring below open {col}", f"L={L} P={P} M={M}", f[M] / M - g[P] / P)
                    if P + 2 in g: note(f"ring energy grows {col}", f"L={L} P={P}", (g[P + 2] / (P + 2) - g[P] / P))
        for k, (s, n) in worst.items():
            print(f"J2={J2}  {k:28s} least slack {s:+.9f} at {n}", flush=True)
