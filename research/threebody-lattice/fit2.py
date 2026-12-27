"""fit2.py STATE [folds] SETS...: like fit.py, with the longer-range families of ext.py. A set is a + list of groups:
P DH HEG HSS E M Q (nearest neighbours) and [EM][ab][abcG][qp|s|*] e.g. EaG* = direction field, nearest x smooth range, all contents; EaGs only the staggered-spin ones. Each set is also compared with the set named after @."""
import glob, time; from ext import *
name, folds = sys.argv[1], int(sys.argv[2]); sets = sys.argv[3:]; out = os.path.join(os.environ.get("OUT", "/home/claude/n10/big"), name); lat, st, nup = load(os.environ.get("BASE", name)); g = geom(lat); xs = spec(lat); L = lat.L; n1 = g["names"]; nm = n1 + xs["names"]; K1 = len(n1)
fs = sorted(glob.glob(out + "/[0-9]*.npz"), key=lambda f: int(os.path.basename(f)[:-4]))[:int(os.environ.get("NB", 999))]; d = [np.load(f) for f in fs]; conf, rt, e, O, D_ = [np.concatenate([x[k] for x in d]) for k in ("conf", "rt", "e", "O", "D")]; del d
c = out + f"/ext{len(fs)}.npy"
if os.path.exists(c): O2, D2 = np.load(c)
else: O2, D2, _ = xcall(lat, xs, conf, rt); np.save(c, np.array([O2, D2]))
O = np.hstack([O, O2]); D_ = np.hstack([D_, D2]); nc = 64; ch = np.tile(np.arange(nc), len(e) // nc); ptr = hopptr(lat, conf); hv = hopterms(lat, conf, rt); del rt; dg_ = st.U * (conf == 3).sum(1); assert np.allclose(dg_ + np.add.reduceat(hv.astype(float), ptr[:-1]), e, rtol=1e-5)
one = lambda *k: sum(np.eye(len(nm))[nm.index(x)] for x in k)
def grp(t):
    if t == "P": return [one(n) for n in n1 if n == "g" or n[0] == "J"]
    if t == "DH": return [one(n) for n in n1 if n[:2] in ("DH", "HD")]
    if t == "E": return [one(n, "Ey" + n[2:]) for n in n1 if n[:2] == "Ex"]
    if t == "Exy": return [one(n) for n in n1 if n[:2] in ("Ex", "Ey")]
    if t == "HEG": return [one("Exq:qq", "Eyq:qq")]
    if t == "HSS": return [one("Ex" + z, "Ey" + z) for z in ("p:ss", "q:ss")]
    if t in "MQ": return [one(n) for n in n1 if n[0] == t and n[1] in "qps"]
    return [one(n) for n in xs["names"] if n[:3] == t[:3] and (t[3:] == "*" or (n[5:] == "ss") == (t[3:] == "s"))]
def basis(s): return np.array(sum([grp(t) for t in s.split("+")], [])).T
def solve(B, s, shift):
    o = O[s] @ B; dv = D_[s] @ B; E = e[s].mean(); o = o - o.mean(0); el = e[s] - E; sc = o.std(0) + 1e-12; o /= sc; dv = dv / sc; n = len(el); S = o.T @ o / n; gr = (o * el[:, None]).mean(0); Hm = o.T @ (dv + o * e[s][:, None]) / n; Hm = (Hm + Hm.T) / 2
    w, V = np.linalg.eigh(S); k = w > 1e-4 * w[-1]; T = V[:, k] / np.sqrt(w[k]); M = T.T @ (Hm - E * S) @ T; b = T.T @ gr; return B @ (T @ -np.linalg.solve(M + shift * np.eye(len(b)), b) / sc)
sets_ = [s.split("@")[0] for s in sets]; refs = [(s.split("@") + [None])[1] for s in sets]; Bs = [basis(s) for s in sets_]; shift = float(os.environ.get("SHIFT", 3)); inf = np.zeros((nc, len(sets))); dE = np.zeros((folds, len(sets))); ess = dE.copy()
def test(lams, s):
    lams = np.array(lams); i = np.where(s)[0]; cf = conf[i]; p = hopptr(lat, cf); h_ = np.concatenate([np.arange(ptr[a], ptr[a + 1]) for a in i]); J = hopj(lat, g, st.U, cf, lams[:, :K1], p); J += xcall(lat, xs, cf, np.zeros((len(cf), 8 * L), np.float32), lams[:, K1:], p)[2]; el = dg_[i][:, None] + np.add.reduceat(hv[h_][:, None] * np.exp(J), p[:-1], axis=0)
    lw = 2 * O[i] @ lams.T; w = np.exp(lw - lw.mean(0)); w /= w.mean(0); E1 = (w * el).mean(0); r = w * (el - E1) - (e[i] - e[i].mean())[:, None]; return E1 - e[i].mean(), r, 1 / (w ** 2).mean(0)
lam_all = []
for k in range(folds):
    a = ch % folds != k; b = ~a; lam = [solve(B, a, shift) for B in Bs]; dd, r, es = test(lam, b); dE[k] = dd; ess[k] = es
    for c_ in np.unique(ch[b]): inf[c_] = r[ch[b] == c_].mean(0)
m = dE.mean(0) / L * 1e5; R = inf / L * 1e5; se = lambda x: x.std(ddof=1) / np.sqrt(len(x)); print(name, len(e), "samples, E/site %.5f, shift %g" % (e.mean() / L, shift))
for i, s in enumerate(sets_):
    j = sets_.index(refs[i]) if refs[i] else None; print("%-44s n %3d  %8.2f (%.2f)  ess %.3f %s" % (s, Bs[i].shape[1], m[i], se(R[:, i]), ess[:, i].mean(), "   %7.2f (%.2f) vs %s" % (m[i] - m[j], se(R[:, i] - R[:, j]), refs[i]) if refs[i] else ""), flush=True)
