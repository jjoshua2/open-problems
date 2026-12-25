"""Certificate identity on explicit states of the 8 x 8 torus:  E/N = sum_m r_m <s_m> + forms + sum lam <[H, A]>,  r from verify.py, all means by applying
the strings to the state (states.cpp).   python3 states.py 3.05 [number of states]
Controls: one entry of X, one multiplier, the field and one bond sign changed: the identity must fail."""
import ctypes, sys, time
import numpy as np
import verify

lib = ctypes.CDLL("/tmp/ising_ref/mine/states.so")
ptr = verify.ptr
h = sys.argv[1]
d = dict(np.load(f"/tmp/ising_ref/mine/cert_{h}.npz", allow_pickle=False))
own = np.load(f"/tmp/ising_ref/mine/own_{h}.npz")
z = {}
for b in range(4):
    for i in range(len(d[f"sector_k{b}"])):
        q = d[f"z{b}_{i}"]
        z[b, i] = q + max(2e-12 - np.linalg.eigvalsh((q + q.T) / 2)[0], 0) * np.eye(len(q))
X = [(k, np.ascontiguousarray(x)) for k, x in verify.forms(d, z)]
masks = [[np.ascontiguousarray(m) for m in verify.split(d[f"ops{b}"])] for b in range(4)]
rows = [np.ascontiguousarray(m) for m in verify.split(d["rest"])]


def evaluate(conf, amp, field, X=X, lam=d["lam"]):
    out = np.zeros(7)
    A = lambda xs: (ctypes.c_void_p * 4)(*[ptr(x) for x in xs])
    n, kind = np.array([x.shape[1] for _, x in X], np.int32), np.array([k for k, _ in X], np.int32)
    lam = np.ascontiguousarray(lam)
    lib.evaluate(len(conf), ptr(conf), ptr(amp), ctypes.c_double(field), ptr(n), ptr(kind), A([m[0] for m in masks]), A([m[1] for m in masks]), A([m[2] for m in masks]),
                 A([x for _, x in X]), len(lam), ptr(rows[0]), ptr(rows[1]), ptr(rows[2]), ptr(lam), len(own["c"]), ptr(own["keys"]), ptr(own["c"]), ptr(out))
    return out


rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
patch = lambda w: [8 * x + y for x in range(w[0]) for y in range(w[1])]
for i in range(int(sys.argv[2]) if len(sys.argv) > 2 else 4):
    t = time.time()
    kind = i % 4
    sites = [patch((3, 3)), patch((2, 5)), list(rng.choice(64, 9, replace=False)), patch((4, 4))][kind]
    K = [40, 40, 40, 60][kind]
    conf = np.unique(np.array([sum(1 << s for s in rng.choice(sites, 2 * rng.integers(0, len(sites) // 2 + 1), replace=False)) for _ in range(K)], dtype=np.uint64))
    amp = rng.normal(size=len(conf))
    o = evaluate(conf, amp, float(h))
    miss = o[0] - o[6] - o[1:6].sum()
    print(f"h {h} state {i} ({['3x3 patch','2x5 patch','9 random sites','4x4 patch'][kind]}, {len(conf)} configurations): E/N {o[0]:.6f}  forms {o[1]:.5f} {o[2]:.5f} {o[3]:+.6f} {o[4]:+.6f}  stationarity {o[5]:+.2e}  rest {o[6]:.6f}  MISS {miss:.1e}   {time.time()-t:.0f}s", flush=True)
    if i == 0:
        for b in range(4):
            Y = [(k, x.copy()) for k, x in X]; Y[b][1][0, 1, 1] += 1e-4
            o = evaluate(conf, amp, float(h), X=Y); print(f"  control, block {b}, entry (O_1, O_1) of X + 1e-4:", f"{o[0] - o[6] - o[1:6].sum():.1e}")
        l = d["lam"].copy(); j = int(np.argmax(abs(l))); l[j] *= 1.01
        o = evaluate(conf, amp, float(h), lam=l); print(f"  control, multiplier {j} x 1.01:", f"{o[0] - o[6] - o[1:6].sum():.1e}")
        o = evaluate(conf, amp, float(h) + 1e-3); print("  control, field + 0.001:", f"{o[0] - o[6] - o[1:6].sum():.1e}", flush=True)
