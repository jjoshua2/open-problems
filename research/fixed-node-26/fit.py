"""Exact fixed-node gain of an extra smooth factor e^{v.F} on stored samples (needs only F, dF):
dE = <w (E_L + K |v.dF|^2)>/<w> - <E_L>, w = e^{2 v.F}.  v is fitted on 3/4 of the chains and scored on the other quarter, for all four quarters."""
import os, sys, time, numpy as np, modes
B = os.environ.get("BANKS", "/home/user/banks"); K = 5e5 / 26 / 900; H = 52
class Set:
    def __init__(s, x, e, blocks):
        """x (C,T,52), e (C,T); blocks: list of (F, G, names)"""
        s.C, s.T = e.shape; s.e = e.ravel().astype(float); s.F = np.concatenate([b[0] for b in blocks], 1); s.G = np.concatenate([b[1] for b in blocks], 1); s.names = np.array(sum([list(b[2]) for b in blocks], []))
        s.sd = s.F.std(0) + 1e-30; s.F = (s.F - s.F.mean(0)) / s.sd; s.G /= s.sd[None, :, None]; s.ch = np.repeat(np.arange(s.C), s.T)
    def gram(s, i, w=None):
        A = 0
        for q in range(0, len(s.G), 4096):
            g = s.G[q:q + 4096][:, i].transpose(0, 2, 1); g = g if w is None else g * np.sqrt(w[q:q + 4096, None, None]).astype(np.float32); g = g.reshape(-1, len(i)); A = A + (g.T @ g).astype(float)
        return A
    def fit(s, sel, ridge=1e-3, folds=4, newton=2):
        i = np.flatnonzero(sel); n = len(i); F = s.F[:, i].astype(float); G = s.G[:, i]; A = [s.gram(i, (s.ch % folds == q).astype(float)) for q in range(folds)]; tot = sum(A); out, ess, vs = [], [], []
        for q in range(folds):
            tr = s.ch % folds != q; m = tr.sum(); e = s.e - s.e[tr].mean(); a = K * (tot - A[q]) / m; R = ridge * np.eye(n) * np.trace(a) / n; v = -np.linalg.solve(a + R, F[tr].T @ e[tr] / m)
            for it in range(newton + 1):
                c = F @ v; g = np.einsum("sia,i->sa", G, v.astype(np.float32), optimize=True).astype(float); h = e + K * (g * g).sum(1); w = np.where(tr, 1., 0.) * np.exp(2 * (c - c.mean())); w /= w.sum()
                if it == newton: break
                gr = 2 * F.T @ (w * (h - w @ h)) + 2 * K * np.einsum("sia,sa->i", G, (w[:, None] * g).astype(np.float32), optimize=True) + 2 * R @ v; v = v - np.linalg.solve(a + R, gr / 2)
            te = ~tr; w = np.exp(2 * (c - c.mean()))[te].reshape(-1, s.T); hh = h[te].reshape(-1, s.T); ee = e[te].reshape(-1, s.T); f = lambda i: (w[i] * hh[i]).sum() / w[i].sum() - ee[i].mean(); al = np.arange(len(w)); j = np.array([f(np.delete(al, i)) for i in al])
            out.append((f(al), (len(al) - 1) / len(al) * ((j - j.mean())**2).sum())); ess.append(w.sum()**2 / (w * w).sum() / w.size); vs.append(v / s.sd[i])
        o = np.array(out); return o[:, 0].mean(), np.sqrt(o[:, 1].sum()) / folds, np.mean(ess), np.array(vs)
def linear(s, sel, ridge=1e-3, folds=4):
    """first-order gain 2 v.f + v.A.v scored on held-out chains: what the span could give for small changes"""
    i = np.flatnonzero(sel); n = len(i); F = s.F[:, i].astype(float); A = [K * s.gram(i, (s.ch % folds == q).astype(float)) for q in range(folds)]; tot = sum(A); M = len(F); out = []; vs = []
    for q in range(folds):
        tr = s.ch % folds != q; te = ~tr; a = (tot - A[q]) / tr.sum(); e = s.e - s.e[tr].mean(); v = -np.linalg.solve(a + ridge * np.diag(np.diag(a)), (F[tr] - F[tr].mean(0)).T @ e[tr] / tr.sum()); vs.append(v / s.sd[i])
        c = F[te] @ v; ee = s.e[te]; ch = s.ch[te]; g = np.concatenate([(np.einsum("sia,i->sa", s.G[j:j + 4096][:, i], v.astype(np.float32), optimize=True).astype(float)**2).sum(1) for j in range(0, M, 4096)])[te]
        z = 2 * (c - c.mean()) * (ee - ee.mean()) + K * g; b = np.array([z[ch == u].mean() for u in np.unique(ch)]); out.append((b.mean(), b.var(ddof=1) / len(b)))
    o = np.array(out); return o[:, 0].mean(), np.sqrt(o[:, 1].sum()) / folds, np.array(vs)
Set.linear = linear
def load(bank="bankA", thin=3): z = np.load(f"{B}/{bank}.npz"); return z["x"][:, ::thin], z["e"][:, ::thin]
if __name__ == "__main__":
    t = time.time(); x, e = load(thin=int(sys.argv[1])); wd = [float(a) for a in sys.argv[2].split(",")]; s = Set(x, e, [modes.pairs(x), modes.terms(x, wd)]); print("samples", len(s.e), "terms", len(s.names), "features took %.0f s" % (time.time() - t), flush=True)
    base = np.array([n.split("|")[0] for n in s.names]); P = base == "pair"; cf = np.isin(base, ["f f", "f D f", "f DD f", "f DDD f", "f DDDD f"]); ct = np.isin(base, ["tr DD", "tr DDD", "tr DDDD"]); st = np.array([b.startswith("site") for b in base]); spin = ~(P | cf | ct | st)
    for lab, i in [("pairs", P), ("+ f.f", P | (base == "f f")), ("+ f.D^n.f", P | cf), ("+ Tr D^n", P | ct), ("+ both (charge)", P | cf | ct), ("+ on-site only", P | st), ("+ charge and on-site", P | cf | ct | st), ("+ spin only", P | spin), ("+ everything", P | True)]:
        for r in (1e-3, 1e-2): o = s.fit(i, r); print(f"{lab:24s} n {i.sum():3d} ridge {r:g}  dE {o[0]:7.2f} +- {o[1]:.2f}  ESS {o[2]:.2f}  [{time.time()-t:.0f}s]", flush=True)
