"""Give a longer cell what training did to the same state on a short one: rgrow.py big0.npz small0.npz small1.npz out.npz [factor on the response]
small0 = fold(big0). Tables: big0 + (small1 - small0). Orbitals: small1 = (1 + Y) small0 up to a rotation, Y from filled to empty orbitals; Y is short-ranged and is applied to big0 by displacement (half weight at the largest one).
Pair factors: the change by displacement, held constant beyond the short cell. Response: same coefficients, the constant reset for the longer sum. For another t' or period: --tables only (no orbitals)"""
import argparse, numpy as np, cbf
def grow(B, s0, s1, orb=True, f=1.0):
    g, h = B.geo, s1.geo; l, o = g.lat, h.lat; L, M = h.L, g.L; k = {}
    for q in ("b", "f0", "fm", "hop", "kap", "ja"): k[q] = getattr(B, q) + f * (getattr(s1, q) - getattr(s0, q))
    dx = (l.x[None] - l.x[:, None]) % g.lx; dy = (l.y[None] - l.y[:, None] + g.ly // 2) % g.ly - g.ly // 2; half = h.ly // 2; c = np.minimum(abs(dy), half)
    for q in "wuv": D = (getattr(s1, q) - getattr(s0, q))[0].reshape(h.lx, h.ly); D = D - (D[:, half].mean() if q != "v" else 0); k[q] = getattr(B, q) + f * D[dx, c]
    Phi = B.Phi
    if orb:
        P0 = s0.Phi @ np.linalg.pinv(s0.Phi); Y = s1.Phi @ np.linalg.solve(s0.Phi.T @ s1.Phi, s0.Phi.T) - P0; w = np.where(abs(dy) < half, 1.0, np.where(abs(dy) == half, .5, 0.0)); i = np.broadcast_to((l.x * h.ly + l.y % h.ly)[:, None], (M, M)); j = l.x[None] * h.ly + l.y[None] % h.ly
        far = [abs(np.where(abs(dy) == t, Y[i, j], 0)).max() for t in (0, 2, 4, 6, half)]; print("orbital change by distance along y", np.round(far, 4)); Y2 = np.block([[Y[i + s * L, j + t * L] * w for t in (0, 1)] for s in (0, 1)]); Phi = np.linalg.qr(Phi + f * (Y2 @ Phi))[0]
    return cbf.State(g, B.N, Phi, k.pop("b"), U=B.U, t2=B.t2, prof=B.prof, **k)
def response(d, m, ncl, s=1.0):
    """coefficients for ncl places in the stripe, and the constant for a cell m times longer"""
    c = np.array(d["coef"]).reshape(-1, 3 + bool(d["diag"]), 128); n = len(c)
    if n != ncl: t = np.minimum(np.arange(ncl) * (n - .5) / (ncl - .5), n - 1); lo = np.minimum(t.astype(int), n - 2); u = (t - lo)[:, None, None]; c = (1 - u) * c[lo] + u * c[lo + 1]
    return s * c.ravel(), 1 - s * m * (1 - float(d["c0"]))
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); A = ap.add_argument; A("big"); A("small0"); A("small1"); A("out"); A("factor", type=float, nargs="?", default=1.0); A("--tables", action="store_true"); a = ap.parse_args(); B, z = cbf.load(a.big); s0, _ = cbf.load(a.small0); s1, d = cbf.load(a.small1); st = grow(B, s0, s1, not a.tables)
    c, c0 = response(d, st.geo.L / s1.geo.L, (st.geo.lam + 1) // 2, a.factor); st.save(a.out, coef=c, c0=c0, tau=d["tau"], diag=d["diag"], x=z["x"])
