"""Long-distance d-wave bond correlation (bonds at least dmin rows apart), one number per sample so that rare samples next to a node can be seen: pairfar.py state chains samples thin burn seed nref dmin"""
import sys, numpy as np, cbf, obs, hubbf as H
st, d = cbf.load(sys.argv[1]); nc, ns, thin, burn, seed, nref, dmin = map(int, sys.argv[2:9]); g = st.geo; L, l, nn = g.L, g.lat, g.nn; dy = np.abs((l.y[None] - l.y[:, None] + g.ly // 2) % g.ly - g.ly // 2); mask = dy >= dmin; nm = mask.sum(1)[0]; sg = np.array([-1, -1, 1, 1.])
oc, oe, _, _ = obs.sample(st, nc, ns, thin, burn, seed, d.get("x"), eloc=False); x = np.ascontiguousarray(oc.reshape(-1, L)); i, o = obs.pair(st, x, H.seeds(len(x), seed), nref, mask); s = sg[i[..., 1]]; f = 2 / (L * 4 * nm * 4)
A = {"d-wave": ((o * sg).sum(-1) * s).mean(1) * f, "extended s": o.sum(-1).mean(1) * f}
for k, a in A.items():
    print(sys.argv[1], k, "dy >=", dmin, "samples", len(a))
    for c in (np.inf, 1e-1, 3e-2, 1e-2): b = np.clip(a, -c, c).reshape(ns, nc).mean(0); print(f"   cut at {c:g}: {b.mean(): .2e} +- {b.std(ddof=1) / np.sqrt(nc):.1e}   touched {(np.abs(a) > c).mean():.4f}   rms {a.std():.4f}")
