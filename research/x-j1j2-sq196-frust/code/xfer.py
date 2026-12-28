"""python xfer.py src_host.npz L out.npz : copy f(r) of a trained singlet host onto an L x L cell by displacement (wrap to [-L/2, L/2))."""
import sys, numpy as np
z = np.load(sys.argv[1]); L = int(sys.argv[2]); f = z["f"]; Ls = int(round(np.sqrt(f.shape[0]))); N = L * L
w = lambda d, n: (d + n // 2) % n - n // 2
# average source values that map to the same wrapped displacement on the target
acc = {}; 
for i in range(Ls * Ls):
    for j in range(Ls * Ls):
        dx, dy = w(j // Ls - i // Ls, Ls), w(j % Ls - i % Ls, Ls)
        acc.setdefault((dx, dy), []).append(f[i, j])
g = np.zeros((N, N))
for i in range(N):
    for j in range(N):
        dx, dy = w(j // L - i // L, L), w(j % L - i % L, L)
        key = (dx, dy) if (dx, dy) in acc else (-dx, -dy)
        if key in acc: g[i, j] = np.mean(acc[key])
np.savez(sys.argv[3], f=g, x=np.zeros((0, N), int), name=f"xfer-{Ls}")
print("wrote", sys.argv[3], "from", Ls, "to", L, "nonzero", int((g != 0).sum()))
