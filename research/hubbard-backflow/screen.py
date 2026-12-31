"""Energies of untrained starting states with different stripes: screen.py tables.npz t2 lx ly chains samples burn lam,walls,m,V,tp [...] (see partial.py)."""
import sys, time, numpy as np, cbf, hubbf as H, partial
src, _ = cbf.load(sys.argv[1]); t2 = float(sys.argv[2]); lx, ly, nc, ns, burn = map(int, sys.argv[3:8])
for spec in sys.argv[8:]:
    p = [float(q) for q in spec.split(",")]; t = time.time(); st, _ = partial.build(src, lx, ly, int(p[0]), int(p[1]), *p[2:5], t2=t2); x = H.random_conf(st.geo.lat, nc, st.N // 2, st.N // 2, 5); r = H.seeds(nc, 5)
    st.run(x, r, burn=burn, eloc=False); oc, oe, _, _ = st.run(x, r, ns=ns); e = oe.mean(0) / st.geo.L; print(f"t2 {t2:g} {spec:24s} E {e.mean():.5f} +- {e.std(ddof=1) / np.sqrt(nc):.5f} var/L {oe.var() / st.geo.L:.3f} {time.time() - t:.0f}s", flush=True)
