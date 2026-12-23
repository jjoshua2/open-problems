"""Is a state symmetric, and how are its electrons spread over the momenta along x? symcheck.py state.npz ..."""
import sys, numpy as np, cbf, widen
def broken(st):
    """how far each stripe symmetry moves the occupied projector: |P - S P S'|^2 / 2 = number of electrons moved"""
    L = st.geo.L; P = np.linalg.qr(st.Phi)[0]; P = P @ P.T; o = []
    for f, sw, neg in st.geo.sym: i = np.concatenate([f + L * sw, f + L * (1 - sw)]) if sw else np.concatenate([f, f + L]); s = np.concatenate([np.ones(L), (-1.0) ** neg * np.ones(L)]); Q = P[np.ix_(i, i)] * s[:, None] * s[None]; o.append(((P - Q) ** 2).sum() / 2)
    return np.round(o, 3)
if __name__ == "__main__":
    for f in sys.argv[1:]: st, d = cbf.load(f); g = st.geo; print(f, "U", st.U, "t2", st.t2, "N", st.N, "lam", g.lam, "electrons moved by Tx, Tlam, Rx, Ry, spin:", broken(st), "per kx", (widen.filling(st) * g.ly / 16).round(2))
