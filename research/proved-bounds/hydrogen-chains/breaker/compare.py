"""Where do the two expansions differ? One kind of matrix at a time (others zero), author's proof.collect against own.rest, on singlet and triplet pairs."""
import sys
import numpy as np, own, cellrun
import model, proof
name = "chain_16_O_R1.51178_sto3g"
N, e0, h, eri = cellrun.integrals(name); r = len(h)
Z, tr = cellrun.load(name, r)
ps, pt = np.triu_indices(r), np.triu_indices(r, 1)
def blocks(O, K):
    """singlet, triplet (0) and triplet (up up) blocks of the spin-orbital matrix, and the largest singlet-triplet element"""
    K = (K + K.T) / 2
    ud = O.pid[np.ix_(range(r), range(r, 2 * r))].ravel()                    # P = c_q,dn c_p,up  for (p up, q dn)
    M = K[np.ix_(ud, ud)].reshape(r, r, r, r)
    n = np.where(ps[0] == ps[1], .5, .5**.5)
    def V(p, q, sgn, n):
        W = np.zeros((r * r, len(p))); W[p * r + q, range(len(p))] += n; W[q * r + p, range(len(p))] += sgn * n; return W
    Vs, Vt = V(*ps, 1, n), V(*pt, -1, .5**.5)
    M = M.reshape(r * r, r * r)
    uu = O.pid[pt]
    return Vs.T @ M @ Vs, Vt.T @ M @ Vt, K[np.ix_(uu, uu)], abs(Vs.T @ M @ Vt).max()
zero = [np.zeros_like(z) for z in Z]
for i in [None, 0, 1, 2, 3, 4, 5, "all"]:
    W = [z if i == "all" or i == j else o for j, (z, o) in enumerate(zip(Z, zero))]
    O = own.rest(r, e0, h, eri, *W, tr["half"], tr["more"]); K, _ = own.twobody(O, N)
    c, k = proof.collect(N, e0, h, eri, *W, **tr)
    A = proof.pair_matrices(k.x)
    s, t0, t1, mix = blocks(O, K)
    print(i, f"const own - author {O.C - float(c.x):.3e}; singlet {abs(s - (A[0] + A[0].T) / 2).max():.2e}  triplet0 {abs(t0 - (A[1] + A[1].T) / 2).max():.2e} triplet1 {abs(t1 - (A[1] + A[1].T) / 2).max():.2e}; mixing {mix:.1e}; t0-t1 {abs(t0 - t1).max():.1e}", flush=True)
