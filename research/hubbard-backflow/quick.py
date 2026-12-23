import sys, time, numpy as np, hubbf as H, start
lx, ly, nup, lam, ns = map(int, sys.argv[1:6]); p = eval(sys.argv[6]) if len(sys.argv) > 6 else None; ref = int(sys.argv[7]) if len(sys.argv) > 7 else 132
lat, Z, c, w, u, gap = start.start(lx, ly, lam, p, ref); st = H.State(lat, H.tensor(lat, Z, c), w, u); L = lat.L; nc = 32
x = H.random_conf(lat, nc, nup, nup, 1); r = H.seeds(nc, 2); t0 = time.time(); st.run(x, r, seeded=False, burn=80, single=True, eloc=False); t = time.time(); oc, oe, ol, info = st.run(x, r, ns=ns, thin=1, single=True); m, s1, s2 = H.blockerr(oe / L); d = time.time() - t
print(f"{lx}x{ly} lam {lam} gap {gap:.3f} E/site {m:.5f} +- {s1:.5f} ({s2:.5f}) var/L {oe.var() / L:.4f} acc {info[0]:.3f} drift {info[1]:.1e} bad {info[2]} burn {t - t0:.0f}s {oe.size / d:.0f}/s", flush=True)
