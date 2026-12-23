"""Products v_a.v_b of force fields as extra smooth factors.  python products.py offset samples_per_chain out"""
import ctypes as ct, sys, time, numpy as np, fn, fit
s = fn.load("nodes/params-26_30.npz"); NQ = 16; lib = fn.lib; lib.fields.argtypes = [ct.c_double, ct.c_void_p, ct.c_void_p, ct.c_void_p, ct.c_int, ct.c_int, ct.c_int, ct.c_void_p, ct.c_double, ct.c_void_p, ct.c_void_p]; lib.fields.restype = None
names = ["g.6s", "g.6a", "g1s", "g1a", "g1.7s", "g1.7a", "c1", "c2", "c4", "s1", "s2", "s4", "s5", "V", "U", "S"]; ia, ib = np.triu_indices(NQ); keep = [i for i in range(NQ) if names[i] != "S"]
def F(X):
    X = fn.f8(X); q = np.empty((len(X), NQ)); v = np.empty((len(X), NQ, 52)); lib.fields(s.rs, s.b.ctypes.data, s.f.ctypes.data, s.c.ctypes.data, 64, 1, len(X), X.ctypes.data, 100., q.ctypes.data, v.ctypes.data); g = v @ v.transpose(0, 2, 1)
    return np.concatenate([q[:, keep], g[:, ia, ib]], 1)
nm = [names[i] for i in keep] + [f"{names[a]}.{names[b]}" for a, b in zip(ia, ib)]
if __name__ == "__main__":
    t = time.time(); off, T = int(sys.argv[1]), int(sys.argv[2]); x, e = fit.load(thin=1); st = x.shape[1] // T; x, e = x[:, off::st][:, :T], e[:, off::st][:, :T]; X = x.reshape(-1, 52).astype(float); f = F(X); G = np.empty((len(X), len(nm), 52), np.float32); h = 1e-4
    for i in range(52): d = np.zeros(52); d[i] = h; G[:, :, i] = (F(X + d) - F(X - d)) / (2 * h)
    np.savez(f"{fit.B}/{sys.argv[3]}.npz", x=x, e=e, F=f.astype(np.float32), G=G); print("terms", len(nm), "samples", len(X), "time", time.time() - t)
