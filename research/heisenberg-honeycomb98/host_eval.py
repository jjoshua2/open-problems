import sys, numpy as np, time
sys.path.insert(0, 'repo/research/lattice-energy-factor')
import pair
g = np.load('geom.npz'); nn = g['nn'].astype(np.int32); N = 98
hop = np.zeros((N, N))
for i, j in nn: hop[i, j] = hop[j, i] = -1.0
e, v = np.linalg.eigh(hop)
f = np.ascontiguousarray(v[:, :N//2] @ v[:, :N//2].T)
c = pair.Cell(N, nn, 1.0, f)
for seed in (1, 2):
    x = c.start(32, seed)
    t0=time.time()
    x, o, a, xs = c.run(x, pair.HOST, 100+seed, 400, 60, 3, 0)
    m, se = pair.mean_se(o[..., 0])
    print(f'seed {seed}: host {m:.6f} +- {se:.6f} SS total, per site {m/N:.8f} +- {se/N:.2e}, Pauli {4*m:.6f}, acc {a.mean():.3f}, {time.time()-t0:.1f}s')
    np.savez(f'host_seed{seed}.npz', x=x, o=o, xs=xs, f=f)
