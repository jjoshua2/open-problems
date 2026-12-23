"""Which new terms carry energy signal that the present parameters miss? For a saved tbf state: cross-validated share of the local-energy variance
explained by the tangent vectors of each family, on top of the tangent vectors already optimised. tscreen.py state.npz chains per_chain"""
import ctypes, sys, time, numpy as np, scipy.linalg as sl, hubbf as H, tbf, pbf
P, C = H.P, H.C; st, d = tbf.load(sys.argv[1]); nc, per = int(sys.argv[2]), int(sys.argv[3]); g = st.geo; L, lam = g.L, g.lam; l = g.lat; T0 = time.time()
x = d["x"][np.arange(nc) % len(d["x"])].copy(); r = H.seeds(nc, 991); st.run(x, r, burn=60, eloc=False); oc, *_ = st.run(x, r, ns=per, thin=2, eloc=False); conf = oc.transpose(1, 0, 2).reshape(-1, L).copy(); n = len(conf)   # chain by chain
KS = g.KB; e = np.zeros(n); G = np.zeros((n, 2 * L, KS, 2), np.float32); Kk = np.zeros((n, 2 * L, KS), np.float32); p = st.pars(); print("bad", tbf.lib.tlocal(ctypes.byref(p), C(n), P(conf), P(e), C(KS), P(G), P(Kk)))
cls = tbf.classes(g); O = st.evaluate(conf, cls, eloc=False)[3]; tbf.lib.tthreads(4); disp = pbf.disp(g.lx, g.ly, g.rb); print("samples", n, "E", e.mean() / L, "var/L", e.var() / L, f"{time.time() - T0:.0f}s", flush=True)
sw = tbf.FL.astype(np.int8)[conf]; nb = l.nn                                     # +y, -y, +x, -x
def star(c): return c + 4 * (c[:, nb[:, 0]] + 4 * (c[:, nb[:, 1]] + 4 * (c[:, nb[:, 2]] + 4 * c[:, nb[:, 3]].astype(np.int32))))
def lab(n, maps): return tbf.signed(n, [(m, np.ones(n)) for m in maps])[::2]
s5 = np.array(np.unravel_index(np.arange(1024), (4,) * 5))[::-1]; enc = lambda a: sum(4 ** i * a[i] for i in range(5)); refl = [enc(s5[[0, 2, 1, 3, 4]]), enc(s5[[0, 1, 2, 4, 3]])]; swp = enc(tbf.FL[s5])
LF, nF = lab(1024, refl); LA, nA = lab(1024, refl + [swp])
def binned(code, wt, m): o = np.zeros((n, m), np.float32); np.add.at(o, (np.repeat(np.arange(n), code.shape[1]), code.ravel()), 1.0 if wt is None else wt.ravel()); return o
up, dn = star(conf), star(sw); nu = G[:, :, 0, 0]; F = {}
F["star amplitude"] = binned(LA[up], None, nA); F["star field"] = binned(LF[up], nu[:, :L], nF) + binned(LF[dn], nu[:, L:], nF)
def shell(k): return [q for q, (a, b) in enumerate(disp) if min(a, g.lx - a) ** 2 + min(b, g.ly - b) ** 2 == k]
def pairfield(ks): return np.concatenate([sum(binned(4 * c + c[:, g.nbB[:, q]], v, 16) for q in shell(k) for c, v in ((conf, nu[:, :L]), (sw, nu[:, L:]))) for k in ks], 1)
F["pair field, shell 1"] = pairfield([1]); F["pair field, shells 1-2"] = pairfield([1, 2]); F["pair field, shells 1-4"] = pairfield([1, 2, 4, 5])
def pairamp(ks): return np.concatenate([sum(binned(4 * conf + conf[:, g.nbB[:, q]], None, 16) for q in shell(k)) for k in ks], 1)
F["pair amplitude tables 1-4"] = pairamp([1, 2, 4, 5])
def kernel(ks): return np.concatenate([sum(binned(4 * c + c[:, g.nbB[:, q]], v[:, :, q], 16) for q in shell(k) for c, v in ((conf, Kk[:, :L]), (sw, Kk[:, L:]))) for k in ks], 1)
F["endpoint-resolved kernel, 0-1"] = kernel([0, 1]); F["endpoint-resolved kernel, 0-5"] = kernel([0, 1, 2, 4, 5])
def hopin(ks): return np.concatenate([sum(binned(4 * c + c[:, g.nbB[:, q]], v[:, :, q], 16) for q in shell(k) for c, v in ((conf, G[:, :L, :, 0]), (sw, G[:, L:, :, 0]))) for k in ks], 1)
F["conditioned inner hopping, 1-2"] = hopin([1, 2])
prof = (-1.0) ** (l.x + l.y) * np.sign(np.sin(np.pi * (l.y + .5) / lam)); mix = (G[:, :L, 0, 1] + G[:, L:, 0, 1]) * prof[None]; yc = np.minimum(l.y % lam, lam - 1 - l.y % lam)       # moment gate, distance class to the wall
F["moment gate by column"] = binned(np.broadcast_to(yc, (n, L)), mix, lam // 2); F["moment gate x star"] = binned(LA[up], mix, nA)
dx = (l.x[None] - l.x[:, None]) % g.lx; dx = np.minimum(dx, g.lx - dx); dy = (l.y[None] - l.y[:, None] + g.ly // 2) % g.ly - g.ly // 2; low = l.y % lam < lam // 2; dys = np.where(low[:, None], dy, -dy)     # mirror so that every site sits below the mirror plane of its domain
near = (dx <= 2) & (abs(dy) <= 4); code = np.where(near, yc[:, None] + (lam // 2) * (dx + 3 * (dys + 4)), -1); m_ = (lam // 2) * 27; hole = (conf == 0).astype(np.float32); dbl = (conf == 3).astype(np.float32)
def conditioned(field, v): o = np.zeros((n, m_), np.float32); [np.add.at(o.T, code[i][near[i]], (field[:, near[i]] * v[:, i:i + 1]).T) for i in range(L)]; return o
F["moment follows holes"] = conditioned(hole, mix); F["density field follows holes"] = conditioned(hole, nu[:, :L] + nu[:, L:]); F["spin field by column x star"] = None; del F["spin field by column x star"]
med = np.median(e); s = 1.4826 * np.median(abs(e - med)); y = np.clip(e, med - 6 * s, med + 6 * s); fold = (np.arange(n) // per) % 2
def prep(M): M = M - M.mean(0); sd = M.std(0); return M[:, sd > 1e-3 * sd.max()] / sd[sd > 1e-3 * sd.max()]
def r2(M):
    out = []
    for f in (0, 1):
        a, b = fold == f, fold != f; A = M[a] - M[a].mean(0); B = M[b] - M[b].mean(0); S = (A.T @ A).astype(float) / a.sum(); v = A.T @ (y[a] - y[a].mean()).astype(np.float32) / a.sum(); S[np.diag_indices(len(S))] += 3e-3; pr = B @ sl.solve(S, v.astype(float), assume_a="pos").astype(np.float32); t = y[b] - y[b].mean(); out.append((2 * pr @ t - pr @ pr) / (t @ t))
    return np.mean(out), abs(out[0] - out[1]) / 2
base = prep(O); b0 = r2(base); print(f"already optimised parameters {base.shape[1]}: {100 * b0[0]:.2f}% +- {100 * b0[1]:.2f}", flush=True)
F["pair field, shells 2-4"] = pairfield([2, 4, 5])
if len(sys.argv) > 4:                                       # put families in the base first, in order: "star field+pair field, shells 2-4"
    for k in sys.argv[4].split("+"): base = np.concatenate([base, prep(F.pop(k))], 1); b0 = r2(base); print(f"base now with {k}: {base.shape[1]} parameters {100 * b0[0]:.2f}% +- {100 * b0[1]:.2f}", flush=True)
    F = {k: F[k] for k in F if not k.startswith("pair field")}
for k, M in F.items(): M = prep(M); q = r2(np.concatenate([base, M], 1)); print(f"+ {k:34s} {M.shape[1]:4d} parameters: {100 * (q[0] - b0[0]):6.2f}% +- {100 * q[1]:.2f}", flush=True)
print(f"{time.time() - T0:.0f}s")
