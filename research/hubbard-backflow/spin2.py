"""Total spin and long spin waves: spin2.py state.npz chains [chains...]. Exchanges every site with one up electron with every site with one down electron.
In-plane structure factor P(q) = <|sum_a e^{iqr} S+_a|^2 + h.c.>/2 per site = (Sxx + Syy)(q) and out-of-plane Szz(q). <S^2> = L P(0) at S_z = 0. In an ordered antiferromagnet all of them go to zero
with q (Goldstone's theorem); a product state of fixed moments has them finite, and a state with too soft or wrong long waves has them large."""
import sys, numpy as np, cbf, ppf, hubbf as H
def amplitudes(st, resp):
    if resp is None: return lambda X: st.evaluate(X, eloc=False)[1:3]
    R, c, c0 = resp
    def f(X): F, _, _, l, s = R.feat(X, h=False); a = c0 + F @ c; return l + np.log(np.abs(a)), s * np.sign(a)
    return f
def swaps(st, X, amp):
    """for each sample the matrix D[a, b] = psi(spins of a and b exchanged) / psi for down on a, up on b, else 0; its diagonal is 1 on down sites"""
    L = st.geo.L; out = np.zeros((len(X), L, L)); l0, s0 = amp(X)
    for n, x in enumerate(X):
        u, d = np.flatnonzero(x == 1), np.flatnonzero(x == 2); a, e = np.repeat(d, len(u)), np.tile(u, len(d)); z = np.arange(len(a)); y = np.tile(x, (len(a), 1)); y[z, a] = 1; y[z, e] = 2
        cu, cd = np.concatenate([[0], np.cumsum(x & 1)]), np.concatenate([[0], np.cumsum(x >> 1)]); k = lambda c: c[np.maximum(a, e)] - c[np.minimum(a, e) + 1]; l1, s1 = amp(y)
        out[n, a, e] = -(-1.0) ** (k(cu) + k(cd)) * np.exp(l1 - l0[n]) * s1 * s0[n]; out[n, d, d] = 1
    return out
def structure(st, X, D):
    """per sample P(q), Szz(q) on the grid of momenta"""
    g = st.geo; n = len(X); sh = (n, g.lx, g.ly); z = (((X & 1).astype(float) - (X >> 1)) / 2).reshape(sh); S = np.abs(np.fft.fft2(z)) ** 2 / g.L; T = D.reshape(n, g.lx, g.ly, g.lx, g.ly); P = np.fft.ifft2(np.fft.fft2(T, axes=(3, 4)), axes=(1, 2)) * g.L; i, j = np.meshgrid(range(g.lx), range(g.ly), indexing="ij"); return P[:, i, j, i, j].real / g.L, S
if __name__ == "__main__":
    for path, nc in zip(sys.argv[1::2], map(int, sys.argv[2::2])):
        d = dict(np.load(path)); st = (ppf if "F" in d else cbf).load(path)[0]; g = st.geo; x = np.tile(d["x"], (nc // len(d["x"]) + 1, 1))[:nc].astype(np.int8).copy(); r = H.seeds(nc, 91); resp = None
        if "coef" in d: import prf; R = prf.Resp(st); resp = (R, d["coef"], float(d["c0"])); R.run(d["coef"], resp[2], x, r, burn=10, ns=0, eloc=False)
        else: st.run(x, r, burn=40, ns=0, eloc=False)
        P, S = structure(st, x, swaps(st, x, amplitudes(st, resp))); v = lambda a: f"{a.mean():.3f}({a.std(ddof=1) / nc ** .5:.3f})"; hx, hy = g.lx // 2, g.ly // 2
        print(f"{path} U {st.U:g}: <S^2> {(P[:, 0, 0] * g.L).mean():.2f}({(P[:, 0, 0] * g.L).std(ddof=1) / nc ** .5:.2f}), per site {v(P[:, 0, 0])}; plane/z at (0,1) {v(P[:, 0, 1])} {v(S[:, 0, 1])}, (0,2) {v(P[:, 0, 2])} {v(S[:, 0, 2])}, (1,0) {v(P[:, 1, 0])} {v(S[:, 1, 0])}; largest plane {np.unravel_index(P.mean(0).argmax(), P[0].shape)} {P.mean(0).max():.2f}", flush=True)
