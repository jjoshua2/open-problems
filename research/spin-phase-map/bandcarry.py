"""Carry a pair state to another box as a filled band instead of as amplitudes.
f = V inv(U) for the filled orbitals (U, V) of a pairing Hamiltonian whose flattened form is Q = [[a, b], [b, -a]], a = 2/(1+f^2) - 1, b = 2 inv(1+f^2) f.  The range of Q does not depend on
the SU(2) gauge, unlike that of f.  Site factors and a diagonal leave the projected state unchanged but change Q: balance() fixes them.  Then Q is cut at R, copied, flattened again.
python3 bandcarry.py small.npz box R samples out.npz      R = 0: see full()"""
import sys, numpy as np, wide, carry, compact, pair
from scipy.optimize import minimize
def band(f): p = np.linalg.inv(np.eye(len(f)) + f @ f); return 2 * p - np.eye(len(f)), 2 * p @ f
def unband(a, b): e, u = np.linalg.eigh(np.block([[a, b], [b, -a]])); N = len(a); U, V = u[:N, N:], u[N:, N:]; f = V @ np.linalg.inv(U); return (f + f.T) / 2, e[N] - e[N - 1]
def balance(B, f):
    """f -> g_i (f_ij + D_i delta_ij) g_j, the same projected state, with one spin per site on average (a_ii = 0) and no on-site pairing (b_ii = 0) before projection.
    Both conditions are the stationary point of  log det(1 + f^2) / 2 - sum log g_i."""
    c = compact.cells(B); n = c.max() + 1; N = len(f); s0 = np.linalg.norm(f, 2)
    def make(y): g = np.exp(y[:n])[c]; return g[:, None] * (f + np.diag(y[n:][c])) * g
    def L(y): h = make(y); p = np.linalg.inv(np.eye(N) + h @ h); g = np.exp(y[:n])[c]; k = p @ h; return -.5 * np.linalg.slogdet(p)[1] - y[:n][c].sum(), np.concatenate([np.bincount(c, 2 * np.diag(k @ h) - 1), np.bincount(c, np.diag(k) * g * g)])
    y = np.zeros(2 * n); y[:n] = -.5 * np.log(s0 / 2); m = minimize(L, y, jac=True, method="BFGS", options=dict(maxiter=2000, gtol=1e-6)); h = make(m.x); a, b = band(h); return h, np.abs(np.diag(a)).max(), np.abs(np.diag(b)).max()
def full(A, m, B, R):
    """copy matrix m from box A to box B by position in the cubic cell and displacement.  R > 0: pairs closer than R.  R = 0: every displacement that is a shortest one in A, shared equally between
    the shortest images, so that folding the result back into A returns m."""
    v, vA = carry.images(B), carry.images(A); F = np.zeros((B.N, B.N))
    for i in range(B.N):
        D = (B.pos - B.pos[i])[None] + v[:, None]; a = carry.home(A, B.pos[i]); r = np.linalg.norm(D, axis=2); q, j = np.nonzero(r < (R if R else np.linalg.norm(A.L.sum(0)) / 2 + 1e-6)); d = D[q, j]
        if R: keep = np.abs(r[q, j] - r.min(0)[j]) < 1e-6; q, j, d = q[keep], j[keep], d[keep]; w = 1 / (np.abs(r - r.min(0)) < 1e-6).sum(0)[j]
        else: n = np.linalg.norm(d[:, None] + vA[None], axis=2); m0 = n.min(1); own = np.linalg.norm(d, axis=1); keep = own < m0 + 1e-6; j, d = j[keep], d[keep]; w = 1 / (np.abs(n[keep] - m0[keep, None]) < 1e-6).sum(1)
        p = A.pos[a] + d; np.add.at(F[i], j, w * m[a, [A.ix[A.key(k)] for k in p]])
    return (F + F.T) / 2
def move(A, f, B, R): a, b = band(f); g, gap = unband(full(A, a, B, R), full(A, b, B, R)); np.fill_diagonal(g, 0); return g / np.abs(g).max(), gap
if __name__ == "__main__":
    z = np.load(sys.argv[1]); A = wide.Box(str(z["box"])); f = z["f"].astype(float); np.fill_diagonal(f, 0); f, l0, l1 = balance(A, f); a, b = band(f); d = compact.dist(A); q = a * a + b * b; print(sys.argv[1], "conditions off by %.1e %.1e" % (l0, l1), "weight by distance", [round(float(q[(d > l) & (d <= h)].sum() / len(f)), 3) for l, h in ((-1, .1), (.1, .36), (.36, .62), (.62, .8), (.8, .96), (.96, 1.2), (1.2, 2))])
    B = wide.Box(sys.argv[2]); g, gap = move(A, f, B, float(sys.argv[3])); c = pair.Cell(B.N, B.b, 1., np.ascontiguousarray(g)); x = carry.start(A, B, np.random.default_rng(1)); x, o, _, _ = c.run(x, pair.HOST, 3, 80, int(sys.argv[4]) // 16, 2, 0, mode=0); e = pair.mean_se(o[..., 0])
    print("  box", sys.argv[2], "R", sys.argv[3], "gap %.3f" % gap, "energy %.5f(%.5f)" % (e[0] / B.N, e[1] / B.N), flush=True); np.savez_compressed(sys.argv[5], f=g.astype(np.float32), x=x, hist=[e[0] / B.N], box=sys.argv[2], kind="pyrochlore-cubic" if B.cubic else "pyrochlore", ext=np.array(B.ext))
