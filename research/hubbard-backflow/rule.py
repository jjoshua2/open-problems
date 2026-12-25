"""How the tables change with a coupling. rule.py a.npz b.npz [...]: for each term, the weighted regression of its change on its value in the first state (weights: how often each entry is read).
rule.py --mix a.npz b.npz w out.npz [U t2]: the state at a + w (b - a), tables and pair factors entry by entry, orbitals from the mixed projector."""
import sys, numpy as np, cbf
def freq(st, x):
    g = st.geo; s = np.asarray(x).astype(int); o = {}; r = np.zeros(1024); h = np.zeros((4, 4, 4)); k = np.zeros((5, 2, 4)); j = np.zeros(1024)
    for t, c in enumerate((s, np.array([0, 2, 1, 3])[s])):
        q = c + sum(4 ** (d + 1) * c[:, g.nn[:, d]] for d in range(4)); r += np.bincount(q.ravel(), minlength=1024)
        if t == 0: j += np.bincount(q.ravel(), minlength=1024)
        for d in range(4): np.add.at(h[d], (c, c[:, g.nn[:, d]]), 1)
        for d in range(5): m = c % 2 == 1; np.add.at(k[d], ((s == 3).astype(int)[m], c[:, g.nbB[:, d]][m]), 1)
    return dict(f0=r / r.sum(), fm=r / r.sum(), hop=h / h.sum(), kap=k / k.sum(), ja=j / j.sum(), b=np.ones(g.KB) / g.KB)
def mix(a, b, w, **k):
    f = lambda q: (1 - w) * getattr(a, q) + w * getattr(b, q); P = (1 - w) * a.Phi @ a.Phi.T + w * b.Phi @ b.Phi.T; e, v = np.linalg.eigh(-P); print("projector eigenvalues at the cut", -e[a.N - 1:a.N + 1].round(4))
    return cbf.State(a.geo, a.N, v[:, :a.N], f("b"), U=k.get("U", a.U), t2=k.get("t2", a.t2), **{q: f(q) for q in ("f0", "fm", "hop", "kap", "ja", "w", "u", "v")})
if __name__ == "__main__":
    if sys.argv[1] == "--mix": a, b = (cbf.load(f)[0] for f in sys.argv[2:4]); k = dict(zip(("U", "t2"), map(float, sys.argv[6:]))); d = np.load(sys.argv[2]); mix(a, b, float(sys.argv[4]), **k).save(sys.argv[5], x=d["x"], it=0); sys.exit()
    S = [cbf.load(f) for f in sys.argv[1:]]; a, d = S[0]; F = freq(a, d["x"])
    for st, dd in S:
        F2 = freq(st, dd["x"]); x = dd["x"]; print(f"U {st.U:g} t2 {st.t2:g} doublons {(x == 3).mean():.4f} moment of the orbitals {abs(np.diag((st.Phi @ st.Phi.T)[:a.geo.L, a.geo.L:])).mean():.4f}")
        for q in ("b", "f0", "fm", "hop", "kap", "ja"):
            w = (F[q] + F2[q]) / 2; A, B = getattr(a, q), getattr(st, q); c = (w * A).sum(), (w * B).sum()
            if q in ("b", "kap"): A, B = A / a.b[0], B / st.b[0]             # the overall size of the outer hopping changes nothing either
            if q in ("f0", "ja"): A, B = A - c[0], B - c[1]                  # a constant changes nothing
            n = (w * A * A).sum(); s = (w * A * B).sum() / n if n else np.nan; print(f"   {q:4s} rms {np.sqrt((w * B * B).sum()):.4f}  scale {s:.3f}  share explained by the scale {1 - (w * (B - s * A) ** 2).sum() / (w * (B - A) ** 2).sum() if st is not a else 1:.3f}")
        f = st.f0; print("   f0 averaged by site state 0 up dn 2:", np.array([(F2["f0"] * f)[np.arange(1024) % 4 == z].sum() / F2["f0"][np.arange(1024) % 4 == z].sum() for z in range(4)]).round(3), " fm:", np.array([(F2["fm"] * st.fm)[np.arange(1024) % 4 == z].sum() / F2["fm"][np.arange(1024) % 4 == z].sum() for z in range(4)]).round(3)); print("   hop y", (st.hop[0]).round(3).tolist(), "\n   hop x", (st.hop[2]).round(3).tolist())
