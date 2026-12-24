"""Starting states with stripes of any spacing, or none, for a cbf state whose tables exist already: partial.py tables.npz out.npz lx ly lam walls m V tp [t2 [counts]].
Mean field: hopping 1, diagonal hopping tp, in-plane moment m (-1)^(x+y) sin(q (y + 1/2)) and potential V cos(2 q (y + 1/2)), q = walls pi / lam. The pattern repeats every lam rows
with the moment reversed, so walls is odd: walls = 1 is the usual stripe with spacing lam, walls = 3 and lam = 16 has spacing 16/3. walls = 0: uniform moments.
Writes out.npz and out.h.pkl, the parameters of the mean field for ttrain.py --onebody."""
import os, pickle, sys, numpy as np, cbf, meanfield as mf, pbf, hubbf as H

def matrix(G, walls, m, V, tp):
    l, L = G.lat, G.L; q = walls * np.pi / G.lam; y = l.y + .5; d = np.zeros((L, L)); [np.add.at(d, (np.arange(L), n), 1.0) for n in H.Lattice(G.lx, G.ly, 8).nb[:, 4:].T]
    amp = np.round(np.sin(q * y), 12) if walls else np.ones(L); st = (-1.0) ** (l.x + l.y); h = np.kron(np.eye(2), -pbf.hop(l) - tp * d + np.diag(V * np.cos(2 * q * y) * (walls > 0))); M = np.diag(m * st * amp); h[:L, L:] += M; h[L:, :L] += M
    return h, st * np.sign(amp)                                  # and the sign pattern of the moments, used by the mixing gate
def build(src, lx, ly, lam, walls, m, V, tp, t2=None, counts="global", nel=None):
    G = cbf.Geo(lx, ly, lam, 0, src.geo.rb); N = nel or src.N * G.L // src.geo.L; h, prof = matrix(G, walls, m, V, tp); b, k = mf.tables(src, G); assert walls % 2 != lam % 2, "the moment must reverse after lam rows"
    return cbf.State(G, N, mf.by_momentum(h, G, N, counts=counts), b, U=src.U, t2=src.t2 if t2 is None else t2, prof=prof, **k, **{z: getattr(src, z) for z in ("f0", "fm", "hop", "kap", "ja")}), h
if __name__ == "__main__":
    a = sys.argv; src, _ = cbf.load(a[1]); st, h = build(src, *map(int, a[3:7]), *map(float, a[7:10]), *(float(q) for q in a[10:11]), *a[11:12]); st.save(a[2], it=0); par = mf.parameters(h, st.geo); pickle.dump(par, open(a[2].replace(".npz", ".h.pkl"), "wb"))
    V = mf.orbitals(par, st.geo, st.N, counts="global"); print("parameters", len(par), "projector error", abs(V @ V.T - st.Phi @ st.Phi.T).max())
