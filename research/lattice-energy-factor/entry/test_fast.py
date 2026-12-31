"""python test_fast.py state_dir     fast.cpp against state.cpp: a Metropolis walk with its proposals, local-energy batches, unrelated rows; and the time per row"""
import ctypes, os, sys, time, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); d = sys.argv[1]; P = lambda a: a.ctypes.data_as(ctypes.c_void_p); C = int(sys.argv[2]) if len(sys.argv) > 2 else 64; STEPS = int(sys.argv[3]) if len(sys.argv) > 3 else 400
def load(name):
    L = ctypes.CDLL(f"{here}/{name}.so"); L.qmbl_init((d + "/state.bin").encode())
    def fn(x): x = np.ascontiguousarray(x, np.int8); re, im = np.empty(len(x)), np.empty(len(x)); t = time.time(); L.logpsi(P(x), len(x), x.shape[1], P(re), P(im)); fn.t += time.time() - t; fn.n += len(x); return re, im
    fn.t = fn.n = 0; return fn
A, B = load("libstate"), load("libfast"); z = np.load(d + "/state.npz"); b = np.asarray(z["bonds"]); N = len(z["f"]); r = np.random.default_rng(1); x = np.load(d + "/configs.npz")["x"][:8]; x = np.concatenate([x] * (C // 8)); worst = 0
def compare(x, what): global worst; p, q = A(x), B(x); e = max(abs(p[0] - q[0]).max(), abs(np.exp(1j * p[1]) - np.exp(1j * q[1])).max()); worst = max(worst, e); return p[0]
l = compare(x, "start")
for s in range(STEPS):
    k = b[r.integers(len(b), size=C)] if s % 3 else r.integers(N, size=(C, 2)); y = x.copy(); i = np.arange(C); y[i, k[:, 0]], y[i, k[:, 1]] = x[i, k[:, 1]], x[i, k[:, 0]]
    if s % 50 == 49:                      # a local-energy batch in between: every exchange of eight configurations, with and without the configuration itself
        w = np.concatenate([np.array(([v] if h % 2 else []) + [np.where(np.arange(N) == a, v[c], np.where(np.arange(N) == c, v[a], v)) for a, c in b if v[a] != v[c]]) for h, v in enumerate(x[:8])]); tb, nbf = B.t, B.n; compare(w, "local"); tl = (B.t - tb) / (B.n - nbf)
    m = compare(y, "walk"); acc = r.random(C) < np.exp(2 * (m - l)); x[acc] = y[acc]; l = np.where(acc, m, l)
print(f"{d}: largest difference {worst:.1e}; per row {A.t/A.n*1e6:.0f} us from scratch, {B.t/B.n*1e6:.0f} us with memory ({tl*1e6:.0f} us in a local-energy batch)")
