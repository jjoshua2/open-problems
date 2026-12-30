"""Paired energies of two states on the same configurations, half of the chains sampled from each: pmeas.py A.npz B.npz out.npz startA.npz chains per [thin] [burnB]
Prints E_B - E_A per site: on A's samples B is reweighted, on B's samples A is; errors from a jackknife over chains. Resumable."""
import sys, os, time, numpy as np, hubbf as H, pbf, resplib as Q
fa, fb, out, start = sys.argv[1:5]; nc, per = map(int, sys.argv[5:7]); thin = int(sys.argv[7]) if len(sys.argv) > 7 else 4; burn = int(sys.argv[8]) if len(sys.argv) > 8 else 40; h = nc // 2
S = []
for f in (fa, fb): st, d = pbf.load(f); S.append((Q.Resp(st, single=False), d["coef"], float(d["c0"]))); L = st.geo.L
if os.path.exists(out): z = np.load(out); x, r, e, l = z["x"], z["r"], z["e"], z["l"]
else:
    x = np.load(start)["x"][:nc].copy(); r = H.seeds(nc, 977); xb, rb = x[h:].copy(), r[h:].copy(); S[1][0].run(S[1][1], S[1][2], xb, rb, burn=burn, eloc=False); x[h:], r[h:] = xb, rb; e = l = np.empty((2, nc, 0))       # e[s] energies of state s
def at(s, c): R, co, c0 = S[s]; rr = H.seeds(len(c), 1); _, oe, ol, _ = R.run(co, c0, c.copy(), rr, ns=1, thin=0); return oe[0], ol[0]
def diff(e, l):
    g = l[1] - l[0]; d = []
    for own, sg, s in ((slice(0, h), 1, 0), (slice(h, nc), -1, 1)):
        q = sg * g[own]; w = np.exp(q - q.max()); o, p = e[s][own], e[1 - s][own]
        def f(k): return sg * ((w[k] * p[k]).sum() / w[k].sum() - o[k].mean()) / L
        k = np.arange(len(q)); j = np.array([f(np.delete(k, i)) for i in k]); v = f(k); d.append((v, np.sqrt((len(k) - 1) * j.var()), w.sum() ** 2 / (w ** 2).sum() / w.size))
    a = np.array(d); wt = 1 / a[:, 1] ** 2; return a, (wt * a[:, 0]).sum() / wt.sum(), wt.sum() ** -.5
while e.shape[2] < per:
    t = time.time(); en, ln = np.empty((2, nc)), np.empty((2, nc))
    for s, own in ((0, slice(0, h)), (1, slice(h, nc))):
        R, co, c0 = S[s]; xo, ro = x[own].copy(), r[own].copy(); oc, oe, ol, i = R.run(co, c0, xo, ro, ns=1, thin=thin); x[own], r[own] = xo, ro; en[s, own], ln[s, own] = oe[0], ol[0]; en[1 - s, own], ln[1 - s, own] = at(1 - s, oc[0])
    e, l = np.concatenate([e, en[:, :, None]], 2), np.concatenate([l, ln[:, :, None]], 2); np.savez(out + ".tmp.npz", x=x, r=r, e=e, l=l); os.replace(out + ".tmp.npz", out)
    if e.shape[2] > 1 and (e.shape[2] % 4 == 0 or e.shape[2] == per): a, m, er = diff(e, l); print(f"{e[0].size} dE {m:+.6f} +- {er:.6f} | on A {a[0, 0]:+.6f}({a[0, 1]:.6f}) share {a[0, 2]:.2f} | on B {a[1, 0]:+.6f}({a[1, 1]:.6f}) share {a[1, 2]:.2f} | E_A {e[0, :h].mean() / L:.5f} E_B {e[1, h:].mean() / L:.5f} {time.time() - t:.0f}s", flush=True)
