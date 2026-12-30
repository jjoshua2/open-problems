"""python collect4.py cell chains samples thin out.npz     samples of the second-order state with E_L, R, W, h, K of all neighbours (K: third term of imaginary time)"""
import sys, time, numpy as np; from collect import *
from collect import _l
_l.table4.argtypes = [I, I, ip, ip, dp, dp, ip, ip, I, ip, dp]
t0 = time.time(); c, x, tw, r = hosts.cell(sys.argv[1]); C, n, thin = map(int, sys.argv[2:5]); x = np.concatenate([x] * (C // len(x) + 1))[:C]; nr = second.near(c, -1); x, o, a, xs = second.run2(c, nr, x, tw, 43, 80, n, thin, 0); X = np.ascontiguousarray(xs.reshape(-1, c.N), np.int32); nb = len(c.bi); print("samples", len(X), "%.0f s" % (time.time() - t0), flush=True)
o = np.empty((len(X), nb + 1, 5)); _l.table4(c.N, nb, c.bi, c.bj, c.J, c.f, *nr, len(X), X, o); np.savez(sys.argv[5], X=X.astype(np.int8), o=o, tw=tw, C=C); print("done %.0f s" % (time.time() - t0))
