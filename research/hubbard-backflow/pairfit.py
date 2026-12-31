"""How much of the local energy can any short-ranged singlet pairing explain, to first order around a trained determinant state?
pairfit.py state.npz chains samples. An occupied pair (amplitude from a d-, or s-wave field) is exchanged for an empty pair of any shape: one free number for every kind of singlet bond with |dx|, |dy| <= 2 on every
row of the stripe, tied by the stripe's symmetry. Regression of E_loc on those directions: R^2, corrected for the number of directions by splitting the chains into halves, and the energy that R^2 can gain,
R^2 var(E_loc) / (sites x excitation energy)."""
import sys, time, numpy as np, cbf, ppf, pairscan, hubbf as H
def shapes(g, r=2):
    """tied singlet bond matrices: translation along x, by one stripe along y, and both reflections"""
    l, L, lam = g.lat, g.L, g.lam; dx = (l.x[None] - l.x[:, None] + g.lx // 2) % g.lx - g.lx // 2; dy = (l.y[None] - l.y[:, None] + g.ly // 2) % g.ly - g.ly // 2; key = {}
    for i, j in zip(*np.nonzero((abs(dx) <= r) & (abs(dy) <= r))):
        a, b = sorted(((int(l.y[i]) % lam, int(dy[i, j])), (int(l.y[j]) % lam, -int(dy[i, j])))); m = sorted(((lam - 1 - a[0], -a[1]), (lam - 1 - b[0], -b[1]))); key.setdefault((abs(int(dx[i, j])), min((a, b), tuple(m))), []).append((i, j))
    out = []
    for k in sorted(key): S = np.zeros((L, L)); S[tuple(np.array(key[k]).T)] = 1; assert np.allclose(S, S.T); out.append(S)
    return out, sorted(key)
if __name__ == "__main__":
    st, D = cbf.load(sys.argv[1]); nc, ns = map(int, sys.argv[2:4]); g, L = st.geo, st.geo.L; h, a, e = pairscan.onebody(st); q = np.linalg.qr(st.Phi)[0]; Q = np.eye(2 * L) - q @ q.T; Ss, _ = shapes(g); Z = np.zeros((L, L))
    x = np.tile(D["x"], (nc // len(D["x"]) + 1, 1))[:nc].astype(np.int8).copy(); t = time.time(); oc, oe, _, _ = st.run(x, H.seeds(nc, 80), burn=40, ns=ns, thin=3); X = oc.reshape(-1, L); E = oe.ravel(); E = E - E.mean(); half = np.tile(np.arange(nc) % 2, ns); print(sys.argv[1], len(X), "configurations", len(Ss), "pair shapes", round(time.time() - t), "s", flush=True)
    dF = []; 
    for S in Ss: d = Q @ np.block([[Z, S], [-S, Z]]) @ Q; dF.append((d - d.T) / 2)
    dF = np.array(dF)
    for name in ("d", "s", "d_wall"):
        A = q.T @ ppf.pairfunction(h + .3 * Q, .03 * pairscan.channels(g)[name], st.N)[0] @ q; F0 = q @ (A - A.T) @ q.T / 2; O = ppf.State(st, F0).evaluate(X, dF, eloc=False)[3]; O = O - O.mean(0); s = O.std(0); O = O[:, s > 1e-9 * s.max()] / s[s > 1e-9 * s.max()]; k = O.shape[1]
        rho = O.T @ E / len(E) / E.std(); w = np.linalg.lstsq(O.T @ O / len(E) + 1e-3 * np.eye(k), O.T @ E / len(E), rcond=None)[0]; raw = 1 - np.var(E - O @ w) / np.var(E); held = []
        for z in (0, 1):
            u, v = half == z, half != z; w = np.linalg.solve(O[u].T @ O[u] / u.sum() + 1e-3 * np.eye(k), O[u].T @ E[u] / u.sum()); p = O[v] @ w; held.append(np.corrcoef(p, E[v])[0, 1])
        print(f"occupied pairs {name:7s}: {k} directions, R^2 on the fitted samples {raw:.5f} (noise alone {k/len(E):.5f}), correlation on the unused half {held[0]:+.4f} {held[1]:+.4f} (noise {2**.5/len(E)**.5:.4f}), largest |rho| {abs(rho).max():.4f}, R^2 var/L {raw*E.var()/L*1e3:.4f} mE [{time.time()-t:.0f}s]", flush=True)
