"""Best short formula for the local tables: the closest state in the quantum metric S = cov(d log psi). The formula's coefficients are fitted together with the parameters that stay free (orbitals, hopping, pair factors).
project.py state.npz out.npz formula chains samples thin burn seed"""
import sys, numpy as np, cbf, obs, hubbf as H
S5 = cbf.S5; own = S5[0]; h, u, d, p = np.array([(S5[1:] == k).sum(0) for k in range(4)]).astype(float); one = np.ones(1024)
def cols(kind):
    """features of the 1024-entry tables: list of (name, vector)"""
    o = lambda k: (own == k) * 1.0; N = {0: "empty", 1: "same", 2: "opposite", 3: "double"}
    if kind == "none": return []
    if kind == "own": return [(N[k], o(k)) for k in range(4)]
    if kind == "counts": return [(N[k] + s, o(k) * f) for k in range(4) for s, f in (("", one), (" *empty nb", h), (" *opposite nb", d), (" *double nb", p))]
    if kind == "exit": return [(N[k], o(k)) for k in range(4)] + [("opposite *empty nb", o(2) * h), ("opposite *opposite nb", o(2) * d), ("double *open nb", o(3) * (h + d)), ("empty *double nb", o(0) * p)]
    if kind == "exit1": return [(N[k], o(k)) for k in range(4)] + [("occupied by opposite *open nb", (o(2) + o(3)) * (h + d))]
    if kind == "mom": return [(N[k], o(k)) for k in range(4)] + [("opposite *empty nb", o(2) * h), ("any *(opposite+double) nb", d + p)]
FORMS = {"counts": dict(f0="counts", fm="counts", ja="counts"), "counts-noja": dict(f0="counts", fm="counts", ja="none"), "exit": dict(f0="exit", fm="mom", ja="none"), "exit1": dict(f0="exit1", fm="mom", ja="none"), "own": dict(f0="own", fm="own", ja="none"), "f0own": dict(f0="own"), "fmown": dict(fm="own"), "f0exit": dict(f0="exit"), "f0counts": dict(f0="counts"), "f0exit1": dict(f0="exit1"), "noja": dict(ja="none")}
def main(path, out, form, nc=256, ns=32, thin=2, burn=30, seed=5, quiet=False):
    st, D = cbf.load(path); L = st.geo.L; cls = cbf.classes(st.geo); n = cls["n"]; sc = 1 / np.sqrt(cls["size"]); oc, _, _, _ = obs.sample(st, nc, ns, thin, burn, seed, D.get("x"), eloc=False); O = st.evaluate(oc.reshape(-1, L), cls, eloc=False)[3].astype(np.float64); O -= O.mean(0); S = O.T @ O / len(O); F = FORMS[form]
    names, X, t0 = [], [], np.zeros(n); fixed = np.zeros(n, bool)
    for q, kind in F.items():
        c = cls[q].ravel(); a, b = cls["r" + q]; fixed[a:b] = True; cnt = np.bincount(c[c >= 0], minlength=n); t0 += np.bincount(c[c >= 0], getattr(st, q).ravel()[c >= 0], n) / np.maximum(cnt, 1)
        for nm, f in cols(kind): v = np.bincount(c[c >= 0], f[c >= 0], n) / np.maximum(cnt, 1); X.append(v); names.append(q + ": " + nm)
    X = np.array(X).T.reshape(n, -1); fr = np.flatnonzero(~fixed); A = np.concatenate([X, np.eye(n)[:, fr]], 1); reg = np.concatenate([np.full(X.shape[1], 1e-7), np.full(len(fr), 1e-3) * np.diag(S)[fr].mean()]); G = A.T @ S @ A; G[np.diag_indices(len(G))] += reg; c = np.linalg.solve(G, A.T @ S @ t0); th = A @ c; dl = th - t0      # free part of th is a change, fixed part the new value
    dist = dl @ S @ dl; whole = t0 @ S @ t0; s2 = st.updated(cls, dl)
    if not quiet:
        print(f"{form}: {X.shape[1]} coefficients instead of {fixed.sum()}; distance^2 per site {dist / L:.5f}, without the tables {whole / L:.4f}, share kept {1 - dist / whole:.4f}")
        for nm, v in zip(names, c): print(f"   {nm:36s} {v: .4f}")
    s2.save(out, x=oc[-1], it=0); return dict(zip(names, c[: len(names)])), dist / L
if __name__ == "__main__": main(*sys.argv[1:4], *map(int, sys.argv[4:9]))
