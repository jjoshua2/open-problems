import sys, numpy as np, pair, cells
src, L, out, J = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
z = np.load(src); f = z["f"]; Ls = int(round(np.sqrt(f.shape[0]))); N = L * L
w = lambda d, n: (d + n // 2) % n - n // 2
acc = {}
for i in range(Ls * Ls):
    for j in range(Ls * Ls):
        dx, dy = w(j // Ls - i // Ls, Ls), w(j % Ls - i % Ls, Ls)
        acc.setdefault((abs(dx), abs(dy)) if abs(dx) >= abs(dy) else (abs(dy), abs(dx)), []).append(f[i, j])
val = {k: float(np.mean(v)) for k, v in acc.items()}
def get(dx, dy):
    a, b = abs(dx), abs(dy)
    if a < b: a, b = b, a
    if (a, b) in val: return val[(a, b)]
    # beyond the source: use the source value at the same direction on its outer shell
    for s in range(1, 4):
        aa, bb = a - s, max(b - s, 0)
        if aa < bb: aa, bb = bb, aa
        if (aa, bb) in val: return val[(aa, bb)]
    return 0.0
g = np.zeros((N, N))
for i in range(N):
    for j in range(N):
        if i == j: continue
        g[i, j] = get(w(j // L - i // L, L), w(j % L - i % L, L))
Lc, M, b, Jc = cells.cell(f"sq-{L}x{L}-{J}")
c = pair.Cell(N, b, Jc, g)
x = c.start(16, 7)
np.savez(out, f=g, x=x, name=f"xfer-{Ls}")
print("wrote", out, "zeros offdiag", int((g[np.eye(N)==0]==0).sum()))
