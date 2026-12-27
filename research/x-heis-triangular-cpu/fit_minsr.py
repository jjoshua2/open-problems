import numpy as np, sys, time, json, resource
sys.path.insert(0, '.')
import pair
name = sys.argv[1]; steps = int(sys.argv[2]); seed = int(sys.argv[3]); S = int(sys.argv[4])
rate = float(sys.argv[5]); eps = float(sys.argv[6])
f0 = np.load(f'src/f_{name}_1_1.npy') if not __import__('os').path.exists(f'f_{name}_1_1.npy') else np.load(f'f_{name}_1_1.npy')
N = f0.shape[0]; L = int(round(N ** 0.5))
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as Hm
cl = Hm.triangular_cluster('LxL', L, 'O')
b = [(i, j) for i, j, _ in cl['nn']]
cls = np.arange(N * N, dtype=np.int32)
K = N * N
v = f0.ravel().copy()
start = sys.argv[7] if len(sys.argv) > 7 else ''
x = None
if start:
    z = np.load(start); v = z['f'].ravel().copy(); x = z['x']
c = pair.Cell(N, b, 1.0, np.ascontiguousarray(v.reshape(N, N)))
chains = 16
if x is None: x = c.start(chains, seed)
T = max(1, S // chains)
sg = np.ones(N * N)
t0 = time.time(); hist = []
out = f'fitminsr_{name}_{seed}.npz'
for it in range(steps):
    c.f = np.ascontiguousarray(v.reshape(N, N))
    x, o, a, xs = c.run(x, pair.HOST, 1000 * seed + it, 40 if it == 0 else 3, T, 2, 0)
    e = o[..., 0].ravel()
    X = np.ascontiguousarray(xs.reshape(-1, N))
    Om = np.empty((len(X), K))
    pair._l.derivs(N, c.f, K, cls, sg, len(X), X, Om)
    ok = np.isfinite(e) & np.isfinite(Om).all(1)
    Oc = Om[ok] - Om[ok].mean(0); ec = e[ok] - e[ok].mean()
    ns = len(ec)
    G = Oc @ Oc.T / ns
    G[np.diag_indices(ns)] += eps
    w = np.linalg.solve(G, ec / ns)
    dv = -rate * (Oc.T @ w)
    dv = dv.reshape(N, N); np.fill_diagonal(dv, 0.0)
    s = np.abs(v).max()
    mx = np.abs(dv).max()
    if mx > 0.03 * s: dv *= 0.03 * s / mx
    v = v + dv.ravel()
    hist.append(float(e[ok].mean() / N))
    print(f'step {it+1}: E/N {hist[-1]:.6f} acc {a.mean():.3f} t {time.time()-t0:.0f}s rssKB {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}', flush=True)
    np.savez(out, f=v.reshape(N, N), x=x, hist=hist)
