"""Screen for cbf states (see tscreen.py). Which new terms carry energy signal that the present parameters miss? For a saved tbf state: cross-validated share of the local-energy variance
explained by the tangent vectors of each family, on top of the tangent vectors already optimised. tscreen.py state.npz chains per_chain"""
import ctypes, sys, time, numpy as np, scipy.linalg as sl, hubbf as H, tbf, pbf, cbf
P, C = H.P, H.C; st, d = cbf.load(sys.argv[1]); nc, per = int(sys.argv[2]), int(sys.argv[3]); g = st.geo; L, lam = g.L, g.lam; l = g.lat; T0 = time.time()
x = d["x"][np.arange(nc) % len(d["x"])].copy(); r = H.seeds(nc, 991); st.run(x, r, burn=60, eloc=False); oc, *_ = st.run(x, r, ns=per, thin=2, eloc=False); conf = oc.transpose(1, 0, 2).reshape(-1, L).copy(); n = len(conf)   # chain by chain
KS = g.KB; e = np.zeros(n); nu, mu = np.zeros((2, n, 2 * L), np.float32); G = np.zeros((n, 2 * L, KS), np.float32); Kk = np.zeros((n, 2 * L, KS, 2), np.float32); p = st.pars(); print("bad", cbf.lib.clocal(ctypes.byref(p), C(n), P(conf), P(e), C(KS), P(nu), P(mu), P(G), P(Kk)))
cls = cbf.classes(g); O = st.evaluate(conf, cls, eloc=False)[3]; cbf.lib.cthreads(4); disp = pbf.disp(g.lx, g.ly, g.rb); print("samples", n, "E", e.mean() / L, "var/L", e.var() / L, f"{time.time() - T0:.0f}s", flush=True)
sw = tbf.FL.astype(np.int8)[conf]; nb = l.nn                                     # +y, -y, +x, -x
def star(c): return c + 4 * (c[:, nb[:, 0]] + 4 * (c[:, nb[:, 1]] + 4 * (c[:, nb[:, 2]] + 4 * c[:, nb[:, 3]].astype(np.int32))))
def lab(n, maps): return tbf.signed(n, [(m, np.ones(n)) for m in maps])[::2]
s5 = np.array(np.unravel_index(np.arange(1024), (4,) * 5))[::-1]; enc = lambda a: sum(4 ** i * a[i] for i in range(5)); refl = [enc(s5[[0, 2, 1, 3, 4]]), enc(s5[[0, 1, 2, 4, 3]])]; swp = enc(tbf.FL[s5])
LF, nF = lab(1024, refl); LA, nA = lab(1024, refl + [swp])
def binned(code, wt, m): o = np.zeros((n, m), np.float32); np.add.at(o, (np.repeat(np.arange(n), code.shape[1]), code.ravel()), 1.0 if wt is None else wt.ravel()); return o
F = {}; prof = st.prof
def shell(k): return [q for q, (a, b) in enumerate(disp) if min(a, g.lx - a) ** 2 + min(b, g.ly - b) ** 2 == k]
def pairs(ks, v): return np.concatenate([sum(binned(4 * c + c[:, g.nbB[:, q]], w, 16) for q in shell(k) for c, w in ((conf, v[:, :L]), (sw, v[:, L:]))) for k in ks], 1)
F["field, shell 2"] = pairs([2], nu); F["field, shells 2-4"] = pairs([2, 4, 5], nu); F["moment, shells 2-4"] = pairs([2, 4, 5], mu * np.tile(prof, 2))
def bypair(ks, v): return np.concatenate([sum(binned(4 * c + c[:, g.nbB[:, q]], w[:, :, q], 16) for q in shell(k) for c, w in ((conf, v[:, :L]), (sw, v[:, L:]))) for k in ks], 1)
F["outer kernel, shells 2-5"] = bypair([2, 4, 5], Kk[..., 0]); F["inner hopping, shells 2-5"] = bypair([2, 4, 5], G)
F["outer kernel with spin flip"] = bypair([0, 1, 2], Kk[..., 1] * prof[g.nbB][None][:, np.tile(np.arange(L), 2)])
three = lambda c, a, b: c.astype(np.int32) + 4 * (np.minimum(a, b) + 4 * np.maximum(a, b))
def far(v): return sum(binned(three(c, c[:, g.nbB[:, q]], c[:, g.nbB[:, [i for i in range(KS) if disp[i] == ((-disp[q][0]) % g.lx, (-disp[q][1]) % g.ly)][0]]]), w, 64) for q in shell(4) for c, w in ((conf, None if v is None else v[:, :L]),) + (() if v is None else ((sw, v[:, L:]),)))
F["amplitude, triples at distance 2"] = far(None); F["field, triples at distance 2"] = far(nu)
yc = np.minimum(l.y % lam, lam - 1 - l.y % lam); mix = (mu[:, :L] + mu[:, L:]) * prof[None]; dx = (l.x[None] - l.x[:, None]) % g.lx; dx = np.minimum(dx, g.lx - dx); dy = (l.y[None] - l.y[:, None] + g.ly // 2) % g.ly - g.ly // 2; low = l.y % lam < lam // 2; dys = np.where(low[:, None], dy, -dy)
near = (dx <= 2) & (abs(dy) <= 4); code = np.where(near, yc[:, None] + (lam // 2) * (dx + 3 * (dys + 4)), -1); m_ = (lam // 2) * 27; hole = (conf == 0).astype(np.float32)
def conditioned(field, v): o = np.zeros((n, m_), np.float32); [np.add.at(o.T, code[i][near[i]], (field[:, near[i]] * v[:, i:i + 1]).T) for i in range(L)]; return o
F["moment follows holes"] = conditioned(hole, mix); F["density field follows holes"] = conditioned(hole, nu[:, :L] + nu[:, L:]); F["amplitude, holes by column"] = conditioned(hole, hole)
med = np.median(e); s = 1.4826 * np.median(abs(e - med)); y = np.clip(e, med - 6 * s, med + 6 * s); fold = (np.arange(n) // per) % 2
def prep(M): M = M - M.mean(0); sd = M.std(0); return M[:, sd > 1e-3 * sd.max()] / sd[sd > 1e-3 * sd.max()]
def r2(M):
    out = []
    for f in (0, 1):
        a, b = fold == f, fold != f; A = M[a] - M[a].mean(0); B = M[b] - M[b].mean(0); S = (A.T @ A).astype(float) / a.sum(); v = A.T @ (y[a] - y[a].mean()).astype(np.float32) / a.sum(); S[np.diag_indices(len(S))] += 3e-3; pr = B @ sl.solve(S, v.astype(float), assume_a="pos").astype(np.float32); t = y[b] - y[b].mean(); out.append((2 * pr @ t - pr @ pr) / (t @ t))
    return np.mean(out), abs(out[0] - out[1]) / 2
base = prep(O); b0 = r2(base); print(f"already optimised parameters {base.shape[1]}: {100 * b0[0]:.2f}% +- {100 * b0[1]:.2f}", flush=True)
if len(sys.argv) > 4:                                       # put families in the base first, in order: "star field+pair field, shells 2-4"
    for k in sys.argv[4].split("+"): base = np.concatenate([base, prep(F.pop(k))], 1); b0 = r2(base); print(f"base now with {k}: {base.shape[1]} parameters {100 * b0[0]:.2f}% +- {100 * b0[1]:.2f}", flush=True)
for k, M in F.items(): M = prep(M); q = r2(np.concatenate([base, M], 1)); print(f"+ {k:34s} {M.shape[1]:4d} parameters: {100 * (q[0] - b0[0]):6.2f}% +- {100 * q[1]:.2f}", flush=True)
print(f"{time.time() - T0:.0f}s")
