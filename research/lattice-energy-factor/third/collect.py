"""python collect.py cell chains samples thin out.npz     samples of the second-order state (guide without zeros) with the per-bond tables of all neighbours"""
import ctypes, os, sys, time, numpy as np; here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here + "/../second"); import hosts, pair, second
from numpy.ctypeslib import ndpointer as nd
_l = ctypes.CDLL(here + "/liblocal.so"); I = ctypes.c_int; ip, dp = pair.ip, pair.dp; _l.table3.argtypes = [I, I, ip, ip, dp, dp, ip, ip, I, ip, dp, nd(np.float32, flags="C")]
def table3(c, nr, X): X = np.ascontiguousarray(X, np.int32); n = len(c.bi); o = np.empty((len(X), n + 1, 4)); H = np.empty((len(X), n + 1, n), np.float32); _l.table3(c.N, n, c.bi, c.bj, c.J, c.f, *nr, len(X), X, o, H); return o, H
if __name__ == "__main__":
    t0 = time.time(); c, x, tw, r = hosts.cell(sys.argv[1]); C, n, thin = map(int, sys.argv[2:5]); x = np.concatenate([x] * (C // len(x) + 1))[:C]; nr = second.near(c, -1); x, o, a, xs = second.run2(c, nr, x, tw, 41, 80, n, thin, 0); X = xs.reshape(-1, c.N); print(sys.argv[1], X.shape, "%.0f s" % (time.time() - t0), flush=True)
    o, H = table3(c, nr, X); np.savez(sys.argv[5], X=X.astype(np.int8), o=o, H=H, tw=tw, C=C); print("done %.0f s" % (time.time() - t0))
