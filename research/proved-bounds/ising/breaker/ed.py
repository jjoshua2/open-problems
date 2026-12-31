"""Referee's own lowest energies of H = -sum ZZ - h sum X on small cells, and a proved floor for each.

    python3 ed.py OUT.json W P ringW ringP h [h ...] [full]

Bonds come from a set of unordered pairs, so no pair counts twice. Lanczos (two passes) in the Z basis, half space (even under the flip of
all spins) or the full space with "full". Floor: E0 >= min_i (H v)_i / v_i for positive v (all off-diagonal elements are -h or 0)."""
import ctypes, json, os, sys, time
for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np
from scipy.linalg import eigh_tridiagonal

HERE = os.path.dirname(os.path.abspath(__file__))
LIB = "/tmp/ising_ref/mine/flip.so"
if not os.path.exists(LIB):
    os.system(f"g++ -O3 -march=native -shared -fPIC -o {LIB} {HERE}/flip.cpp")
lib = ctypes.CDLL(LIB)
lib.least.restype = ctypes.c_double


def bonds(W, P, ringW, ringP):
    out = set()
    for x in range(W):
        for y in range(P):
            for dx, dy in ((1, 0), (0, 1), (-1, 0), (0, -1)):
                u, v = x + dx, y + dy
                if ringW: u %= W
                if ringP: v %= P
                if 0 <= u < W and 0 <= v < P and (u, v) != (x, y):
                    out.add(frozenset((x * P + y, u * P + v)))
    return sorted(tuple(sorted(b)) for b in out)


def ground(W, P, ringW, ringP, h, full=False, floor=True, tol=1e-13, vector=True):
    n = W * P
    B = bonds(W, P, ringW, ringP)
    m = n if full else n - 1
    N = 1 << m
    s = np.arange(N, dtype=np.uint32)
    d = np.zeros(N)
    for a, b in B:
        d -= 1.0 - 2.0 * (((s >> a) ^ (s >> b)) & 1)
    del s
    ptr = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    F = np.empty(N)
    def H(v):
        lib.flipsum(ptr(v), ptr(F), m, int(not full))
        return d * v - h * F
    first = np.exp(-(d - d.min()) * 0.5 / h)
    first /= np.linalg.norm(first)
    al, be = [], []
    old, v, E = None, first, 0.0
    for it in range(300):                                   # first pass: tridiagonal matrix
        w = H(v)
        a = float(v @ w)
        w -= a * v
        if old is not None: w -= be[-1] * old
        b = float(np.linalg.norm(w))
        al.append(a); be.append(b)
        e, y = eigh_tridiagonal(al, be[:-1], select="i", select_range=(0, 0)) if it else (np.array([a]), np.ones((1, 1)))
        if it > 5 and abs(y[-1, 0]) * b < 1e-9 and abs(e[0] - E) < tol * abs(e[0]): break
        E = e[0]
        old, v = v, w / b
    E, y = float(e[0]), y[:, 0]
    if not vector: return dict(E=E, steps=len(al), bonds=len(B)), None
    x, old, v = y[0] * first, None, first                    # second pass: the vector
    for k in range(1, len(al)):
        w = H(v) - al[k - 1] * v
        if old is not None: w -= be[k - 2] * old
        old, v = v, w / be[k - 1]
        x += y[k] * v
    x /= np.linalg.norm(x)
    if x.sum() < 0: x = -x
    Hx = H(x)
    rayleigh, res = float(x @ Hx), float(np.linalg.norm(Hx - E * x))
    del Hx, old, v, w
    out = dict(E=E, rayleigh=rayleigh, residual=res, steps=len(al), bonds=len(B))
    if floor:
        best, seen = -1e300, ctypes.c_size_t(0)
        x = np.maximum(x, 1e-300)
        for k in range(16 if n > 20 else 60):
            lib.flipsum(ptr(x), ptr(F), m, int(not full))
            q = lib.least(ptr(d), ptr(F), ptr(x), ctypes.c_double(h), ctypes.c_size_t(N), n, ctypes.byref(seen))
            assert q < -1e299 or seen.value == N
            best = max(best, q)
            if E - best < (3e-7 if n > 20 else 3e-10): break
            x = h * F / (d - E)
        out.update(floor=best, sweeps=k, seen=seen.value)
    return out, x


if __name__ == "__main__":
    out, W, P, rw, rp = sys.argv[1], *map(int, sys.argv[2:6])
    full = "full" in sys.argv
    for h in [a for a in sys.argv[6:] if a != "full"]:
        t = time.time()
        r, _ = ground(W, P, rw, rp, float(h), full)
        r.update(W=W, P=P, ringW=rw, ringP=rp, h=h, full=full, seconds=round(time.time() - t, 1))
        print(json.dumps(r), flush=True)
        with open(out, "a") as f:
            f.write(json.dumps(r) + "\n")
