"""Paired starting states from a cbf state and the one-body Hamiltonian behind its orbitals (ttrain.py --onebody), on any cell of the same stripe period.
pstart.py tables.npz h.pkl|lam,walls,m,V,tp lx ly t2 chains samples burn channel:field[:reg] [...] [out.npz]: energy for every field; with out.npz the last field is saved with its walkers.
Channels: see pairscan.channels. channel:field:reg adds an on-site part, needed where the d-wave field vanishes on an occupied level (its pair amplitude would be infinite). The second argument is a trained h file or a mean field as in partial.py."""
import pickle, sys, time, numpy as np, cbf, ppf, pairscan, partial, meanfield as mf, hubbf as H
def base(tables, one, lx, ly, t2, anti=(0, 0), N=None):
    src, _ = cbf.load(tables); N = N or src.N * lx * ly // src.geo.L
    if one.endswith(".pkl"):
        G = cbf.Geo(lx, ly, src.geo.lam, 0, src.geo.rb); par = pickle.load(open(one, "rb")); need = {k for k, _ in mf.basis(G)[2].values()}; h = ppf.hamiltonian({k: par.get(k, 0.0) for k in need}, G); prof = src.prof if G.L == src.geo.L else None
    else: p = [float(q) for q in one.split(",")]; G = cbf.Geo(lx, ly, int(p[0]), 0, src.geo.rb); h, prof = partial.matrix(G, int(p[1]), *p[2:5])
    if any(anti): cbf.edges(G, *anti); h = ppf.signed(h, G)
    b, k = mf.tables(src, G); k.update({} if prof is None else {"prof": prof}); return cbf.State(G, N, np.linalg.eigh(h)[1][:, :N], b, U=src.U, t2=t2, **k, **{z: getattr(src, z) for z in ("f0", "fm", "hop", "kap", "ja")}), h
def pairfunction(h, S, N, r=5.0):
    """ppf.pairfunction, safe for levels the field cannot pair (its node on an occupied momentum): their pair amplitude is infinite, and here it is r times the largest regular one"""
    M = len(h); L = M // 2; Z = np.zeros((L, L)); D = np.block([[Z, S], [-S, Z]]); lo, hi = np.linalg.eigvalsh(h)[[0, -1]]
    for _ in range(45):
        mu = (lo + hi) / 2; A = h - mu * np.eye(M); e, v = np.linalg.eigh(np.block([[A, D], [-D, -A]])); v = v[:, M:]; lo, hi = (mu, hi) if (v[M:] ** 2).sum() < N else (lo, mu)
    p, s, q = np.linalg.svd(v[:M]); bad = s < 1e-6; s[bad] = s[~bad].min() / r; F = -((p / s) @ q @ v[M:].T); F = (F - F.T) / 2      # F = -(u^T)^-1 w^T, with u = p s q
    return F / np.abs(F).max(), dict(mu=mu, gap=2 * e[M], unpaired=int(bad.sum()))
def paired(b, h, channel, f, reg=0.0): F, inf = pairfunction(h, f * ppf.signed(pairscan.channels(b.geo)[channel] + reg * np.eye(b.geo.L), b.geo), b.N); return ppf.State(b, F), inf
if __name__ == "__main__":
    a = sys.argv; lx, ly = int(a[3]), int(a[4]); nc, ns, burn = map(int, a[6:9]); b, h = base(a[1], a[2], lx, ly, float(a[5])); L = b.geo.L
    for spec in [q for q in a[9:] if ":" in q]:
        ch, f, *reg = spec.split(":"); t = time.time(); st, inf = paired(b, h, ch, float(f), *map(float, reg)); x = H.random_conf(b.geo.lat, nc, b.N // 2, b.N // 2, 5); r = H.seeds(nc, 5); st.run(x, r, burn=burn, ns=0, eloc=False); _, oe, _, info = st.run(x, r, ns=ns, thin=1); e = oe.mean(0) / L
        print(f"{a[1]} {a[2]} {lx}x{ly} t2 {b.t2:g} {spec:12s} E {e.mean():.5f} +- {e.std(ddof=1) / nc ** .5:.5f} var/L {oe.var() / L:.3f} gap {inf['gap']:.3f} unpaired levels {inf['unpaired']} acc {info[0]:.2f} drift {info[1]:.0e} [{time.time() - t:.0f}s]", flush=True)
    if a[-1].endswith(".npz"): st.save(a[-1], x=x, it=0)
