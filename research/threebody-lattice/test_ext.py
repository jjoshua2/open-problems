"""ext features and hop changes against literal recounts, 6x12"""
import numpy as np; from ext import *
lat = H.Lattice(6, 12); L = 72; rng = np.random.default_rng(0); x = H.random_conf(lat, 4, 31, 31, 1); r = rng.normal(size=(4, 8 * L)).astype(np.float32); e = spec(lat); K = len(e["names"]); W = kernels(lat); g = geom(lat)
def feat(s):
    q = (s & 1) + (s >> 1) - 1.; z = ((s & 1) - 1. * (s >> 1)) * (-1.) ** (lat.x + lat.y); A = dict(q=q, s=z, p=q * q); o = []
    def V(a, k): v = np.zeros(L); [np.add(v, w * A[a][((lat.x + dx) % 6) * 12 + (lat.y + dy) % 12], out=v) for dx, dy, w in W[k]]; return v
    for n in e["names"]: ch, r1, r2, B, a1, a2 = n[0], n[1], n[2], n[3], n[5], n[6]; o.append(sum((A[B] * V(a1, r1 + p) * V(a2, r2 + p)).sum() for p in ("xy" if ch == "E" else "0")))
    return np.array(o)
ptr = hopptr(lat, x); lam = rng.normal(size=(2, K)) * .01; O, D_, hj = xcall(lat, e, x, r, lam, ptr); tr = hopterms(lat, x, r); assert len(tr) == ptr[-1]; K0 = len(g["names"]); l0 = rng.normal(size=(1, K0)) * .02; h0 = hopj(lat, g, 8., x, l0, ptr); er = rew(lat, g, 8., x, r, l0)
for z in range(4):
    f0 = feat(x[z]); assert np.allclose(f0, O[z]); d = np.zeros(K); h_ = ptr[z]
    e1 = 8. * (x[z] == 3).sum() + (tr[ptr[z]:ptr[z + 1]] * np.exp(h0[ptr[z]:ptr[z + 1], 0])).sum(); assert abs(e1 - er[z, 0]) < 1e-4 * abs(e1) + 1e-4
    for i in range(L):
        for k in range(8):
            j = lat.nn[i, k // 2]; b = 1 + k % 2
            if (x[z, i] & b) and not (x[z, j] & b): y = x[z].copy(); y[i] ^= b; y[j] ^= b; df = feat(y) - f0; d += r[z, 8 * i + k] * df; assert np.allclose(lam @ df, hj[h_], atol=1e-4), (z, i, k); assert tr[h_] == r[z, 8 * i + k]; h_ += 1
    assert np.allclose(d, D_[z], atol=1e-5 * np.abs(d).max())
print("ext ok", K, "features")
