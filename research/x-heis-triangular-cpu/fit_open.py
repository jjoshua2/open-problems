import numpy as np, sys, time, json
sys.path.insert(0, 'src')
import pair, opt
name = sys.argv[1]; steps = int(sys.argv[2]); seed = int(sys.argv[3]); S = int(sys.argv[4])
f0 = np.load(f'src/f_{name}_1_1.npy'); N = f0.shape[0]
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as Hm
from qrec_verify import instance as I
inst = json.load(open(f"/workspace/hubbard/qmbl/data/Heisenberg/{name}.json"))
kind, size = I.triangular_dims(inst)
cl = Hm.triangular_cluster(kind, size, inst["boundary"])
b = [(i, j) for i, j, _ in cl["nn"]]
# independent parameters for each ordered pair i != j; diagonal unused
cls = np.arange(N * N, dtype=np.int32).reshape(N, N)
K = N * N
v = f0.ravel().copy()
c = pair.Cell(N, b, 1.0, np.ascontiguousarray(f0))
chains = 16
x = c.start(chains, seed)
T = max(1, S // chains)
t0 = time.time()
rate = 0.02; eps = 1e-2
sg = np.ones(N * N)
hist = []
for it in range(steps):
    c.f = np.ascontiguousarray(v.reshape(N, N))
    x, o, a, xs = c.run(x, pair.HOST, 1000 * seed + it, 40 if it == 0 else 3, T, 2, 0)
    e = o[..., 0].ravel()
    X = np.ascontiguousarray(xs.reshape(-1, N))
    O = np.empty((len(X), K))
    pair._l.derivs(N, c.f, K, np.ascontiguousarray(cls.ravel()), sg, len(X), X, O)
    m = np.median(e)
    ok = np.isfinite(e) & (np.abs(e - m) < 20 * np.median(np.abs(e - m)) + 1e-9) & np.isfinite(O).all(1)
    dv = opt.sr(O[ok], e[ok], rate, eps)
    dv = dv.reshape(N, N); np.fill_diagonal(dv, 0)
    s = np.abs(v).max()
    dv = np.clip(dv, -0.05 * s, 0.05 * s)
    v = v + dv.ravel()
    hist.append(e[ok].mean() / N)
    print(f'step {it+1}: E/N {hist[-1]:.6f} acc {a.mean():.3f} t {time.time()-t0:.0f}s', flush=True)
    np.savez(f'src/fit_{name}_{seed}.npz', f=v.reshape(N, N), x=x, hist=hist)
