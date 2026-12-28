import sys, numpy as np, pair, cells
src, L, out, J = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
z = np.load(src); f = z["f"]; Ls = int(round(np.sqrt(f.shape[0]))); N = L * L
w = lambda d, n: (d + n // 2) % n - n // 2
acc = {}
for i in range(Ls * Ls):
    for j in range(Ls * Ls):
        acc.setdefault((w(j // Ls - i // Ls, Ls), w(j % Ls - i % Ls, Ls)), []).append(f[i, j])
g = np.zeros((N, N)); miss = 0
for i in range(N):
    for j in range(N):
        dx, dy = w(j // L - i // L, L), w(j % L - i % L, L)
        key = (dx, dy) if (dx, dy) in acc else (-dx, -dy)
        if key in acc: g[i, j] = np.mean(acc[key])
        else: miss += 1
Lc, M, b, Jc = cells.cell(f"sq-{L}x{L}-{J}")
c = pair.Cell(N, b, Jc, g)
x = c.start(16, 7)
np.savez(out, f=g, x=x, name=f"xfer-{Ls}")
print("wrote", out, "missing", miss, "nan", int(np.isnan(g).sum()), "x", x.shape)
