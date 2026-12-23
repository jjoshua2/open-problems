"""fit.py STATE [folds] : linear-method fit of extra factors on part of the chains, energy change on the chains left out, by reweighting the same samples.
Groups: P pair factors (g, 10 shells x 4), DH counts, Ex+Ey signed direction (ours), M plain count, Q axis difference, HEG the one electron-gas term, HSS spins around empty/double sites."""
import sys, os, glob, numpy as np; from big import *
name = sys.argv[1]; folds = int(sys.argv[2]) if len(sys.argv) > 2 else 4; out = os.path.join(os.environ.get("OUT", "/home/claude/n10/big"), name); lat, st, nup = load(name); g = geom(lat); nm = g["names"]; L = lat.L
fs = sorted(glob.glob(out + "/[0-9]*.npz"), key=lambda f: int(os.path.basename(f)[:-4])); d = [np.load(f) for f in fs]; conf, rt, e, O, D_ = [np.concatenate([x[k] for x in d]) for k in ("conf", "rt", "e", "O", "D")]
nc = 64; ch = np.tile(np.arange(nc), len(e) // nc); print(len(e), "samples, E/site %.5f +- %.5f" % (e.mean() / L, np.std([e[ch == c].mean() for c in range(nc)], ddof=1) / 8 / L), "var/L %.4f" % (e.var() / L))
ix = {k: [i for i, n in enumerate(nm) if f(n)] for k, f in dict(P=lambda n: n == "g" or n[0] == "J", DH=lambda n: n[:2] in ("DH", "HD"), Ex=lambda n: n[:2] == "Ex", Ey=lambda n: n[:2] == "Ey", M=lambda n: n[0] == "M", Q=lambda n: n[0] == "Q").items()}
f = lambda n: nm.index(n); one = lambda i: np.eye(len(nm))[i]
def basis(tags):
    B = []
    for t in tags:
        if t == "E": B += [one(a) + one(b) for a, b in zip(ix["Ex"], ix["Ey"])]           # isotropic
        elif t == "Exy": B += [one(i) for i in ix["Ex"] + ix["Ey"]]
        elif t == "HEG": B += [one(f("Exq:qq")) + one(f("Eyq:qq"))]
        elif t == "HSS": B += [one(f("Ex" + z)) + one(f("Ey" + z)) for z in ("p:ss", "q:ss")]
        else: B += [one(i) for i in ix[t]]
    return np.array(B).T
def solve(B, s, shift):
    o = O[s] @ B; dv = D_[s] @ B; E = e[s].mean(); o = o - o.mean(0); el = e[s] - E; sc = o.std(0) + 1e-12; o /= sc; dv = dv / sc; n = len(el)
    S = o.T @ o / n; gr = (o * el[:, None]).mean(0); Hm = o.T @ (dv + o * e[s][:, None]) / n - np.outer(gr * 0, gr); Hm = (Hm + Hm.T) / 2; w, V = np.linalg.eigh(S); k = w > 1e-4 * w[-1]; T = V[:, k] / np.sqrt(w[k]); M = T.T @ (Hm - E * S) @ T; b = T.T @ gr; x = -np.linalg.solve(M + shift * np.eye(len(b)), b); return B @ (T @ x / sc)
def test(lams, s):   # energy change per site of each parameter vector on samples s, one value per chain (ratio estimator, linearised)
    el = rew(lat, g, st.U, conf[s], rt[s], np.array(lams)); lw = 2 * O[s] @ np.array(lams).T; w = np.exp(lw - lw.mean(0)); w /= w.mean(0); E1 = (w * el).mean(0); ess = 1 / (w ** 2).mean(0); r = (w * (el - E1)) - (e[s] - e[s].mean())[:, None]; c = ch[s]; return E1 - e[s].mean(), np.array([r[c == k].mean(0) for k in np.unique(c)]), ess
sets = [s.split("+") for s in "P P+HEG P+HSS P+E P+Exy P+M P+Q P+DH P+DH+HEG P+DH+E P+DH+M P+DH+Q P+DH+E+M+Q".split()]; Bs = [basis(s) for s in sets]; shift = float(os.environ.get("SHIFT", 3)); dE = np.zeros((folds, len(sets))); inf = []; es = []
for k in range(folds):
    a = ch % folds != k; b = ~a; lam = [solve(B, a, shift) for B in Bs]; dd, r, ess = test(lam, b); dE[k] = dd; inf.append(r); es.append(ess)
    if k == 0: ins = test(lam, a)[0]
m = dE.mean(0) / L; R = np.concatenate(inf) / L; se = lambda x: x.std(ddof=1) / np.sqrt(len(x)); base = {"P": 0}; names = ["+".join(s) for s in sets]
print("held-out energy change per site, x 1e-5 (error), then against the same set without the three-site group; sample overlap")
for i, n in enumerate(names):
    ref = "P+DH" if n.startswith("P+DH+") else "P" if n != "P" else None; j = names.index(ref) if ref else None
    print("%-14s n %3d  %8.2f (%.2f)   %s   ess %.3f  in-sample %.2f" % (n, Bs[i].shape[1], 1e5 * m[i], 1e5 * se(R[:, i]), "%8.2f (%.2f) vs %s" % (1e5 * (m[i] - m[j]), 1e5 * se(R[:, i] - R[:, j]), ref) if ref else " " * 24, np.mean([x[i] for x in es]), 1e5 * ins[i] / L))
