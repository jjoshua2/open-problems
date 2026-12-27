"""Local energies against the engine; feature changes against full recounts; rew() against sampling-free evaluation of a changed state (pair part) ."""
import numpy as np; from big import *
lat = H.Lattice(6, 8); L = 48; rng = np.random.default_rng(0); W = rng.normal(size=(2, L, lat.E, L)) * np.where(np.arange(lat.E) < 4, 1, .2)[None, None, :, None]; st = H.State(lat, W, np.zeros((L, L)), np.zeros((L, L))); g = geom(lat); K = len(g["names"])
x = H.random_conf(lat, 6, 21, 21, 1); r, ol = ratios(st, x, False); e, O, Dv = dvec(lat, g, 8., x, r); e0 = st.evaluate(x)[0]; print("eloc", np.abs(e / e0 - 1).max())
# brute force features and D
def feat(s):
    q = (s & 1) + (s >> 1) - 1.; z = (s & 1) - 1. * (s >> 1); p = q * q; o = [p.sum()]
    for k in range(g["nsh"]):
        i = g["pl"][:, g["psh"] == k]; o += [.5 * (q[:, None] * q[i]).sum(), .5 * (z[:, None] * z[i]).sum(), .5 * (p[:, None] * p[i]).sum(), (q[:, None] * p[i]).sum()]
    for n in (lat.nn, g["dg"]):
        nh = (s[n] == 0).sum(1); nd = (s[n] == 3).sum(1)
        for m in (1, 2, 3, 4): o += [((s == 3) & (nh == m)).sum(), ((s == 0) & (nd == m)).sum()]
    for c in ((0, 0, 1, -1), (1, -1, 0, 0), (1, 1, 1, 1), (-1, -1, 1, 1)):
        V = {k: a[lat.nn] @ np.array(c, float) for k, a in (("q", q), ("s", z), ("p", p))}; B = dict(q=q, s=z, p=p); o += [(B[f[0]] * V[f[2]] * V[f[3]]).sum() for f in ("q:qq", "q:ss", "q:pp", "q:qp", "p:qq", "p:ss", "p:pp", "p:qp", "s:sq", "s:sp")]
    return np.array(o)
lam = rng.normal(size=(2, K)) * .05; er = rew(lat, g, 8., x, r, lam)
for z in range(6):
    f0 = feat(x[z]); assert np.allclose(f0, O[z]), np.where(~np.isclose(f0, O[z])); d = np.zeros(K); e1 = 8. * (x[z] == 3).sum() * np.ones(2)
    for i in range(L):
        for k in range(8):
            j = lat.nn[i, k // 2]; b = 1 + k % 2
            if (x[z, i] & b) and not (x[z, j] & b): y = x[z].copy(); y[i] ^= b; y[j] ^= b; df = feat(y) - f0; d += r[z, 8 * i + k] * df; e1 += r[z, 8 * i + k] * np.exp(lam @ df)
    assert np.allclose(d, Dv[z], atol=1e-4 * np.abs(d).max()), z; assert np.allclose(e1, er[z]), z
print("features, D and rew ok")
