"""python bonds.py table.npz cell     a separate step of imaginary time for each kind of bond of the pair state: exp(-sum_k dt_k (E_k - its median)), E_k the local energy of the bonds of kind k"""
import sys, numpy as np; from terms import Fit, cross; import hosts, second
def kinds(c, tol=.02):
    """kinds of bonds, from the size of f on them"""
    g = np.abs(c.f[c.bi, c.bj]); g = g / g.max(); r = np.argsort(-g); k = np.empty(len(g), int); n = 0; k[r[0]] = 0
    for a, b in zip(r, r[1:]): n += g[a] - g[b] > tol; k[b] = n
    return k, g
def feats(c, X, H, k):
    nb = len(c.bi); n = k.max() + 1; out = np.empty((len(X), nb + 1, n + 2)); A = np.zeros((c.N, c.N), np.float32); np.add.at(A, (c.bi, c.bj), c.J); A += A.T; P = np.zeros((nb, k.max() + 1), np.float32); P[np.arange(nb), k] = 1; b = np.arange(nb)
    for s in range(0, len(X), 64):
        # last two: D, the diagonal energy, and WD = sum_b h_b [D(x_b) - D(x)], how D changes along the moves of H
        x = X[s:s + 64]; Y = np.repeat(x[:, None].astype(np.float32), nb + 1, 1); Y[:, b, c.bi], Y[:, b, c.bj] = x[:, c.bj], x[:, c.bi]; d = Y[..., c.bi] * Y[..., c.bj] * c.J.astype(np.float32) / 4; out[s:s + 64, :, :n] = (d + H[s:s + 64]) @ P; m = (Y @ A) * Y / 2; out[s:s + 64, :, n] = d.sum(-1); out[s:s + 64, :, n + 1] = -(H[s:s + 64] * (m[..., c.bi] + m[..., c.bj] + A[c.bi, c.bj])).sum(-1)
    return out
if __name__ == "__main__":
    z = np.load(sys.argv[1]); c, _, tw, _ = hosts.cell(sys.argv[2]); X, o, H, C = z["X"], z["o"], z["H"], int(z["C"]); k, g = kinds(c, float(sys.argv[3]) if len(sys.argv) > 3 else .02); Z = feats(c, X, H, k); n = k.max() + 1; print(sys.argv[2], len(X), "kinds: number, |f|, mean energy", [(int((k == a).sum()), round(float(g[k == a].mean()), 3), round(float(np.median(Z[:, -1, a]) / (k == a).sum()), 3)) for a in range(n)])
    q = np.array([(k == a).sum() for a in range(n)]); F = Fit(c, o, X, Z, tw, C); base = [0, 1]; free = [0, 1] + [2 + a for a in range(n - 1)]
    gn = cross(F, free, base); p = F.opt(free, np.arange(C)); print("per bond kind: gain %.0f(%.0f)e-6 share %.2f E %.6f base %.6f" % (gn[0] * 1e6, gn[1] * 1e6, gn[2], *gn[3]), "| all chains %.6f" % F.value(p, np.arange(C))[0], np.round(np.r_[p[:2], p[2:] / F.sc], 4), flush=True)
