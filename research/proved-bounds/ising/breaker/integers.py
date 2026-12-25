"""The author's floors of the exact cells proved in whole numbers, with the referee's own vectors.   python3 integers.py SITES [seconds]

Every line of exact.txt with that number of sites that the table uses. Control: the floor raised to 2e-6 above the lowest energy must fail."""
import ctypes, os, sys, time
from fractions import Fraction as F
import numpy as np
import ed

LIB = "/tmp/ising_ref/mine/integers.so"
if not os.path.exists(LIB): os.system(f"g++ -O3 -march=native -shared -fPIC -o {LIB} {ed.HERE}/integers.cpp")
lib = ctypes.CDLL(LIB); lib.violations.restype = ctypes.c_longlong
p = lambda a: a.ctypes.data_as(ctypes.c_void_p)
start, limit = time.time(), float(sys.argv[2]) if len(sys.argv) > 2 else 1e9
USED = {("1", "0"): "2 2.5 2.8 2.9 3 3.1 3.2 3.5 4", ("0", "0"): "2 2.5 2.8 3.5 4", ("1", "1"): "3"}       # 24 sites: strips, tori, corner
lines = [l.split() for l in open(os.path.join(os.path.dirname(ed.HERE), "exact.txt"))]
lines = [l for l in lines if int(l[0]) * int(l[1]) == int(sys.argv[1]) and (sys.argv[1] == "16" or (l[0] == "4" and l[4] in USED[l[2], l[3]].split()))]
lines.sort(key=lambda l: (l[4] != "3", l[2] + l[3]))
good = 0
for w, q, ow, op, h, low, *_ in lines:
    if time.time() - start > limit: print("time is up"); break
    rw, rp, n = int(ow == "0"), int(op == "0"), int(w) * int(q)
    out, x = ed.ground(int(w), int(q), rw, rp, float(h))
    v = np.floor(x * (2.0**55 / x.max())).astype(np.int64) + 1
    del x
    B = np.array(ed.bonds(int(w), int(q), rw, rp), dtype=np.uint32)
    a, b = B[:, 0].copy(), B[:, 1].copy()
    h20, M = F(h) * 20, F(low) * 10**9
    assert h20.denominator == M.denominator == 1
    seen, least = ctypes.c_int64(), ctypes.c_int64()
    test = lambda m: lib.violations(p(v), n, len(B), p(a), p(b), ctypes.c_int64(int(h20)), ctypes.c_int64(int(m)), ctypes.byref(seen), ctypes.byref(least))
    bad = test(M)
    assert seen.value == 1 << (n - 1) and v.min() > 0
    control = test(int((out["E"] + 2e-6) * 1e9))
    good += bad == 0 and control > 0
    print(f"{w}x{q} open {ow} {op} h {h:4s}: H - ({low}) >= 0 in whole numbers, {bad} violations of {seen.value}, smallest v {least.value}; control above the lowest energy: {control} violations", flush=True)
print("proved", good, "of", len(lines))
