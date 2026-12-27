import numpy as np, sys, time, json, resource
sys.path.insert(0, 'src')
import pair, opt
pass
name = sys.argv[1]; steps = int(sys.argv[2]); seed = int(sys.argv[3]); S = int(sys.argv[4])
f0 = np.load(f'src/f_{name}_1_1.npy'); N = f0.shape[0]
L = int(round(N ** 0.5))
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as Hm
cl = Hm.triangular_cluster('LxL', L, 'O')
b = [(i, j) for i, j, _ in cl["nn"]]
cls = np.arange(N*N, dtype=np.int32).reshape(N, N); K = N*N
# project f0
def project(f):
    v = np.zeros(K); n = np.zeros(K)
    for i in range(N):
        for j in range(N):
            if cls[i, j] >= 0:
                v[cls[i, j]] += f[i, j]; n[cls[i, j]] += 1
    return v / np.maximum(n, 1)
def table(v):
    f = np.zeros((N, N))
    m = cls >= 0
    f[m] = v[cls[m]]
    return f
v = project(f0)
print('K', K, 'proj diff', np.max(np.abs(table(v) - f0)), 'rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, flush=True)
c = pair.Cell(N, b, 1.0, np.ascontiguousarray(table(v)))
chains = 16
x = c.start(chains, seed)
T = max(1, S // chains)
t0 = time.time()
rate = float(sys.argv[5]) if len(sys.argv) > 5 else 0.03
eps = 1e-3
sg = np.ones(N * N)
hist = []
clsf = np.ascontiguousarray(cls.ravel())
for it in range(steps):
    c.f = np.ascontiguousarray(table(v))
    x, o, a, xs = c.run(x, pair.HOST, 1000 * seed + it, 40 if it == 0 else 3, T, 2, 0)
    e = o[..., 0].ravel()
    X = np.ascontiguousarray(xs.reshape(-1, N))
    O = np.empty((len(X), K))
    pair._l.derivs(N, c.f, K, clsf, sg, len(X), X, O)
    m = np.median(e)
    ok = np.isfinite(e) & (np.abs(e - m) < 20 * np.median(np.abs(e - m)) + 1e-9) & np.isfinite(O).all(1)
    dv = opt.sr(O[ok], e[ok], rate, eps)
    s = np.abs(v).max()
    dv = np.clip(dv, -0.05 * s, 0.05 * s)
    v = v + dv
    hist.append(float(e[ok].mean() / N))
    print(f'step {it+1}: E/N {hist[-1]:.6f} acc {a.mean():.3f} t {time.time()-t0:.0f}s rss {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}', flush=True)
    np.savez(f'src/fitfull_{name}_{seed}.npz', f=table(v), x=x, hist=hist, v=v)
