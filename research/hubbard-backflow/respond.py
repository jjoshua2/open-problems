"""Which way does each order move under exp(-tau H)? d<O>/dtau = -2 cov(O_loc, E_loc) at tau = 0, exact for any trial state and real Hermitian O; dO/dE = cov(O_loc, E_loc) / var(E_loc) with E the total energy.
respond.py state.npz chains samples thin burn seed [target energy per site]"""
import sys, numpy as np, cbf, obs, oana
def feats(st, x, prof):
    """per-sample order parameters; prof: signed moment profile M_i used as the weight for the spin order"""
    g = st.geo; L, lx, ly, lam = g.L, g.lx, g.ly, g.lam; l = g.lat; a, b = np.triu_indices(L, 1); dx = np.abs(l.x[a] - l.x[b]); dx = np.minimum(dx, lx - dx); dy = np.abs(l.y[a] - l.y[b]); dy = np.minimum(dy, ly - dy); r = dx + dy
    f = obs.flip(st, x, np.stack([a, b], 1)); W = prof[a] * prof[b]; o = {}; far = r >= 5; o["M2 far (stripe pattern)"] = f[:, far] @ W[far] / (W[far] ** 2).sum() * np.mean(prof ** 2); nn = r == 1; o["S.S nn (xy)"] = f[:, nn].mean(1)
    far3 = r >= 5; ph = np.cos(2 * np.pi * (l.y[a] - l.y[b]) / ly) * 0 + (-1.0) ** (dx + dy); o["plain AFM far"] = f[:, far3] @ ph[far3] / far3.sum()
    n = ((x & 1) + (x >> 1)).astype(float); h = 1 - n; c = np.cos(2 * np.pi * (l.y + .5) / lam); o["charge wave (cos comp.)"] = h @ c * 2 / L; o["charge 2nd harmonic"] = h @ np.cos(4 * np.pi * (l.y + .5) / lam) * 2 / L; o["doublons"] = (x == 3).mean(1)
    H = (x == 0) * 1.; o["nn hole pairs"] = np.mean([(H * H[:, g.nn[:, d]]).mean(1) for d in (0, 2)], 0); o["nn hole-doublon"] = np.mean([(H * (x == 3)[:, g.nn[:, d]]).mean(1) for d in range(4)], 0)
    s = ((x & 1) * 1. - (x >> 1)); o["Sz staggered^2 /L"] = np.mean([(s @ (np.cos(q * l.y) * (-1.0) ** (l.x + l.y))) ** 2 + (s @ (np.sin(q * l.y) * (-1.0) ** (l.x + l.y))) ** 2 for q in (np.pi / lam,)], 0) / L / 4
    em = (n != 1); F = np.zeros((len(x), L, L), np.float32); F[:, a, b] = f; F[:, b, a] = f; I = np.arange(L)
    for d in (2, 3, 4):
        j = I; k = np.zeros((len(x), L), int)
        for z in range(d): j = g.nn[j, 0]; k += em[:, j] if z < d - 1 else 0
        v = F[:, I, j] * (-1) ** d; o[f"spin corr across, d={d}"] = v.mean(1); o[f"  with hole parity, d={d}"] = (v * (1 - 2 * (k % 2))).mean(1)
    return o
if __name__ == "__main__":
    st, d = cbf.load(sys.argv[1]); nc, ns, thin, burn, seed = map(int, sys.argv[2:7]); g = st.geo; L = g.L; oc, oe, _, _ = obs.sample(st, nc, ns, thin, burn, seed, d.get("x")); m = np.array([.047, .151, .249, .306]) if g.lam == 8 else np.sin(np.pi * (np.arange(g.lam // 2) + .5) / g.lam) * .3
    z = g.lat.y % (2 * g.lam); r = z % g.lam; prof = m[np.minimum(r, g.lam - 1 - r)] * np.where(z < g.lam, 1, -1) * (-1.0) ** (g.lat.x + g.lat.y); E = oe * L; o = feats(st, oc.reshape(-1, L), prof); e = E.ravel(); tgt = float(sys.argv[7]) if len(sys.argv) > 7 else None
    print(sys.argv[1], "E/site", oe.mean().round(5), "var/L", round(e.var() / L, 4)); dE = (tgt - oe.mean()) * L if tgt else 0
    for k, v in o.items():
        v = v.reshape(ns, nc); B = 16; ec, vc = [q.reshape(ns, B, -1).transpose(1, 0, 2).reshape(B, -1) for q in (E, v)]; f = lambda s1, se, sv, see, sev: np.array([sv / s1, (sev / s1 - se * sv / s1 ** 2) / (see / s1 - (se / s1) ** 2)])
        val, err = oana.jack(f, np.full(B, ec.shape[1] * 1.), ec.sum(1), vc.sum(1), (ec ** 2).sum(1), (ec * vc).sum(1)); print(f"{k:28s} {val[0]: .5f} +- {err[0]:.5f}   change at first order down to {tgt}: {val[1] * dE: .5f} +- {err[1] * abs(dE):.5f}  ({100 * val[1] * dE / val[0]: .1f} %)")
