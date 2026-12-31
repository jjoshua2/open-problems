"""(1) Only the first component of A and of B (weights 1): the rest is then no spin scalar; its average over spin rotations must equal the rest with the means 1/2 and 1/4.
(2) The allowance: integrals changed by d in the worst direction for the least eigenvector, and by random signs; change of the floor against d (1 + N r + N(N-1)/2 r (r+1))."""
import numpy as np, own, cellrun
import proof
name = "chain_22_O_R1.8_sto6g"
N, e0, h, eri = cellrun.integrals(name); r = len(h); Z, tr = cellrun.load(name, r); Z = [proof.lifted(z) for z in Z]
A = own.rest(r, e0, h, eri, *Z, tr["half"], tr["more"]); B = own.rest(r, e0, h, eri, *Z, tr["half"], tr["more"], components="one")
KA, KB = (lambda K: (K + K.T) / 2)(own.twobody(A, N)[0]), (lambda K: (K + K.T) / 2)(own.twobody(B, N)[0])
ps, pt = np.triu_indices(r), np.triu_indices(r, 1)
def split(O, K):
    ud = O.pid[np.ix_(range(r), range(r, 2 * r))].ravel(); M = K[np.ix_(ud, ud)]
    def V(p, q, s, n): W = np.zeros((r * r, len(p))); W[p * r + q, range(len(p))] += n; W[q * r + p, range(len(p))] += s * n; return W
    Vs, Vt = V(*ps, 1, np.where(ps[0] == ps[1], .5, .5**.5)), V(*pt, -1, .5**.5)
    uu, dd = O.pid[pt], O.pid[tuple(x + r for x in pt)]
    return Vs.T @ M @ Vs, (Vt.T @ M @ Vt, K[np.ix_(uu, uu)], K[np.ix_(dd, dd)])
sa, ta = split(A, KA); sb, tb = split(B, KB)
print(f"one component: constant differs by {abs(A.C - B.C):.1e}; before averaging the up-up and down-down blocks differ by {abs(tb[1] - tb[2]).max():.2e}; "
      f"after averaging: singlet {abs(sa - sb).max():.1e}, triplet {abs(sum(ta) / 3 - sum(tb) / 3).max():.1e}", flush=True)
d = 1e-6; P = N * (N - 1) / 2; bound = d * (1 + N * r + P * r * (r + 1))
base = proof.estimate(N, e0, h, eri, *Z, **tr)
c, k = proof.collect(N, e0, h, eri, *Z, **tr); M = [(m + m.T) / 2 for m in proof.pair_matrices(k.x)]
w = [np.linalg.eigh(m) for m in M]; s = int(w[1][0][0] < w[0][0][0]); v = w[s][1][:, 0]
p, q = (ps, pt)[s]; T = np.zeros((r, r)); f = np.where(p == q, .5, .5**.5); T[p, q] += v * f; T[q, p] += (1, -1)[s] * v * f        # pair function
G = np.einsum("pa,qb->pqab", T, T); sg = np.sign(G + G.transpose(1, 0, 2, 3) + G.transpose(0, 1, 3, 2) + G.transpose(1, 0, 3, 2) + 0)
sg = np.sign(sg + sg.transpose(2, 3, 0, 1)); g1 = np.sign(T @ T.T)
worst = proof.estimate(N, e0 - d, h - d * g1, eri - d * sg, *Z, **tr)
rng = np.random.default_rng(1); x = np.sign(rng.normal(size=(r,) * 4)); x = np.sign(x + x.transpose(1, 0, 2, 3) + x.transpose(0, 1, 3, 2) + x.transpose(1, 0, 3, 2) + .1); x = np.sign(x + x.transpose(2, 3, 0, 1) + .1)
rnd = proof.estimate(N, e0, h, eri + d * x, *Z, **tr)
print(f"allowance for d = 1e-6: bound {bound:.4f}; worst direction found lowers the floor by {base - worst:.4f}, random signs change it by {abs(base - rnd):.4f}", flush=True)
