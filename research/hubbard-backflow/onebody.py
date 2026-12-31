"""Orbitals tied to a short-ranged one-body Hamiltonian h during training. A free rotation of the orbitals has 2,304 symmetric parameters on 16x32 and grows
with the cell; h has a few hundred on any cell, and its values carry over between cells. OneBody holds h on one cell, gives the occupied orbitals (by default the same number
at every momentum along x; see meanfield.by_momentum) and the matrix that turns derivatives for the rotation classes of tbf.classes into derivatives for h."""
import pickle, numpy as np, scipy.sparse as sp, meanfield, tbf

class OneBody:
    def __init__(s, par, G, N, counts=None):
        s.G, s.N, s.counts = G, N, counts; s.keys = sorted(par); lab, sg, keys = meanfield.basis(G); at = {key: (k, q) for k, (key, q) in keys.items()}; L = G.L; s.mat = []
        for key in s.keys: k, q = at[key]; i, j = np.nonzero(lab == k); m = sp.csr_matrix((sg[i, j] * q, (i, j)), shape=(2 * L, 2 * L)); s.mat.append((m + m.T) / 2)
        s.x = np.array([par[k] for k in s.keys]); c = tbf.classes(G, freeze=("B", "h0", "J")); s.row = np.nonzero((G.lat.x == 0) & (G.lat.y < G.lam))[0]; cl = c["O"][s.row]; s.n = c["O"].max() + 1
        _, first = np.unique(cl, return_index=True); assert len(first) == s.n, "every class needs a member in the first rows"; s.first, s.sign = first, c["gO"][s.row].ravel()[first]; s.cl, s.g = c["O"], c["gO"]
        s.solve()
    def par(s): return dict(zip(s.keys, s.x))
    def solve(s):
        h = sum(x * m for x, m in zip(s.x, s.mat)).toarray(); s.occ, s.emp, s.eo, s.eu, s.counts = meanfield.by_momentum(h, s.G, s.N, full=True, counts=s.counts); return s.occ
    def jac(s):
        """(rotation classes, parameters of h): Phi changes by (1 + X) Phi with X = sum_k dh_k sum_{u, o} |u><u|h_k|o><o| / (e_o - e_u)"""
        out = np.empty((s.n, len(s.x))); D = s.eo[None] - s.eu[:, None]; head = s.emp[s.row]
        for k, m in enumerate(s.mat): A = s.emp.T @ (m @ s.occ); A = np.where(abs(A) > 1e-10, A / np.where(D == 0, 1, D), 0.0); out[:, k] = ((head @ A) @ s.occ.T).ravel()[s.first] * s.sign
        return out
if __name__ == "__main__":                                       # check of jac against the change of the occupied space
    import cbf; G = cbf.Geo(8, 16, 8, 0, 4); par = pickle.load(open("states/h_par.pkl", "rb")); o = OneBody(par, G, 112); J = o.jac(); rng = np.random.default_rng(0); d = rng.normal(size=len(o.x)); V0 = o.occ; P = V0 @ V0.T; X = (J @ d)[o.cl] * o.g
    for eps in (1e-3, 1e-4):
        o.x = o.x + eps * d; V = o.solve(); o.x = o.x - eps * d; Q = V @ V.T; F = np.linalg.qr((np.eye(2 * G.L) + eps * X) @ V0)[0]; print(eps, "error of the projector", abs(Q - F @ F.T).max(), "of", abs(Q - P).max())
