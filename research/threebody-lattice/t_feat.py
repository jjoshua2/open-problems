"""triple() against a literal sum over centre and two neighbours with vectors from the minimum images."""
import numpy as np; from model import *
for a in (("4x4", 5, 8, "A1"), ("r10", 4, 8, "B1")):
    c = Cell(*a, solve=False); rng = np.random.default_rng(0); idx = rng.integers(0, c.R, 60); at = {"q": c.q[idx], "s": c.s[idx], "p": c.p[idx]}
    for sh in (1, 2):
        h = np.zeros((c.L, c.L, 2)); n = nbr(c, sh)
        for i in range(c.L):
            for j in n[i]: v = [x for x in c.im[i][j] if x @ x == sh]; assert len(v) == 1; h[i, j] = v[0]
        X, nm = triple(c, "E", sh, sh); W = np.einsum("ija,ila->ijl", h, h)
        # for diagonal neighbours the signed channels are along (1,1),(-1,1): x.x' over the shell gives twice the channel dot product
        for k, f in enumerate(FAM): ref = np.einsum("ijl,zi,zj,zl->z", W, at[f[0]], at[f[2]], at[f[3]]); assert np.allclose(ref, X[idx, k] * sh), (a, sh, f)
        if sh == 1: # E + M + Q channels together span every (centre, neighbour, neighbour) term
            xs = [triple(c, ch)[0][:, 0] for ch in "EMQ"]; opp = sum(c.q[:, i] * c.q[:, n[i, k]] * c.q[:, n[i, k + 1]] for i in range(c.L) for k in (0, 2)); B = np.array(xs + [c.q.sum(1), (c.q[:, :, None] * c.q[:, n] ** 2).sum((1, 2))]).T; r = np.linalg.lstsq(B, opp, rcond=None); assert np.abs(B @ r[0] - opp).max() < 1e-8
    # constant centre is a pair term
    V = c.q[:, nbr(c, 1)]; z = ((V[:, :, 0] - V[:, :, 1]) ** 2 + (V[:, :, 2] - V[:, :, 3]) ** 2).sum(1); Pj = np.hstack([pair(c)[0], np.ones((c.R, 1))]); print(a, "constant centre residual off the pair terms", np.abs(Pj @ np.linalg.lstsq(Pj, z, rcond=None)[0] - z).max())
print("ok")
