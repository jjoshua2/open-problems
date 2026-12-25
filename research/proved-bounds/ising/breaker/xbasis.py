"""Lowest energy in the X basis (even sector) as a check of ed.py and exact.txt with a different matrix.   python3 xbasis.py W P ringW ringP h ..."""
import ctypes, os, sys, time
import numpy as np
from scipy.linalg import eigh_tridiagonal
import ed

LIB = "/tmp/ising_ref/mine/xbasis.so"
if not os.path.exists(LIB): os.system(f"g++ -O3 -march=native -shared -fPIC -o {LIB} {ed.HERE}/xbasis.cpp")
lib = ctypes.CDLL(LIB)
p = lambda a: a.ctypes.data_as(ctypes.c_void_p)
W, P, rw, rp = map(int, sys.argv[1:5])
B = np.array(ed.bonds(W, P, rw, rp), dtype=np.uint32)
n = W * P
for h in sys.argv[5:]:
    t = time.time()
    a_, b_ = B[:, 0].copy(), B[:, 1].copy()
    i = np.arange(1 << (n - 1), dtype=np.uint32)
    v = np.exp(-1.2 * np.bitwise_count(i).astype(float)); del i
    v /= np.linalg.norm(v)
    old, al, be, E = np.zeros_like(v), [], [], 0
    w = np.empty_like(v)
    for it in range(200):
        lib.apply(n, len(B), p(a_), p(b_), ctypes.c_double(float(h)), p(v), p(w))
        a = float(v @ w); w -= a * v
        if be: w -= be[-1] * old
        b = float(np.linalg.norm(w)); al.append(a); be.append(b)
        e = eigh_tridiagonal(al, be[:-1], select="i", select_range=(0, 0), eigvals_only=True)[0] if it else a
        if it > 5 and abs(e - E) < 2e-13 * abs(e): break
        E = e
        old, v, w = v, w / b, old
    print(f"X basis {W}x{P} ring {rw} {rp} h {h}: E {e:.10f}  ({len(al)} steps, {len(B)} bonds, {time.time() - t:.0f}s)", flush=True)
