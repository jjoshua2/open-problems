"""Starts on the tilted 288-site cell from 12x12 tables: with the source's stripe, or without stripes and moments, unpaired or with a weak d-wave field.
starts.py tables.npz out.npz kind chains samples; kind: stripe, plain (free electrons, a closed shell here), or d:field:reg. The word notail keeps the old tail of the doublon-hole factor"""
import sys, time, numpy as np, cbf, ppf, partial, pstart, meanfield as mf, hubbf as H
src, _ = cbf.load(sys.argv[1]); out, kind, nc, ns = sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]); G = cbf.Geo(12, 24, src.geo.lam, 0, src.geo.rb); N = src.N * 288 // src.geo.L; Dx = np.load(sys.argv[1])["x"]; P = np.isin(Dx, (0, 3)).sum(1).mean(); print("doublon-hole tail", src.v[0, 78], "sites", P); b, k = mf.tables(src, G, None if "notail" in sys.argv else P); T = {q: getattr(src, q) for q in ("f0", "fm", "hop", "kap", "ja")}
if kind == "stripe": st = cbf.State(G, N, mf.orbitals(mf.fit(src), G, N), b, U=src.U, **k, **T)
else:
    h, prof = partial.matrix(G, 0, 0.0, 0.0, 0.0); e, v = np.linalg.eigh(h); print("gap", e[N] - e[N - 1]); st = cbf.State(G, N, v[:, :N], b, U=src.U, prof=prof, **k, **T)
    if kind != "plain": ch, f, reg = kind.split(":"); st, inf = pstart.paired(st, h, ch, float(f), float(reg)); print(inf)
x = H.random_conf(G.lat, nc, N // 2, N // 2, 5); r = H.seeds(nc, 5); st.run(x, r, burn=80, ns=0, eloc=False); t = time.time(); _, oe, _, info = st.run(x, r, ns=ns, thin=2); e = oe.mean(0) / G.L; st.save(out, x=x, it=0)
print(f"{out} {kind} U {src.U:g} E {e.mean():.5f} +- {e.std(ddof=1) / nc ** .5:.5f} var/L {oe.var() / G.L:.4f} acc {info[0]:.2f} drift {info[1]:.0e} {time.time() - t:.0f}s", flush=True)
