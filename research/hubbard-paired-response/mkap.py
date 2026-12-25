"""paired start with antiperiodic edges: mkap.py out.npz lx ly nel anti t2 channel:field[:reg] chains [tables.npz h.pkl]"""
import sys, numpy as np, pstart, hubbf as H
a = sys.argv; T = "/mnt/project-files/hubbard-coupling/tprime-16x16/"; tb, one = a[9:11] if len(a) > 10 else (T + "t-0.3_16x8_paired.npz", T + "t-0.3_16x8_unpaired.h.pkl"); lx, ly, N = map(int, a[2:5]); ch, f, *reg = a[7].split(":"); nc = int(a[8])
b, h = pstart.base(tb, one, lx, ly, float(a[6]), tuple(map(int, a[5])), N); st, inf = pstart.paired(b, h, ch, float(f), *map(float, reg)); L = b.geo.L; x = H.random_conf(b.geo.lat, nc, N // 2, N // 2, 5); r = H.seeds(nc, 5); st.run(x, r, burn=60, ns=0, eloc=False); _, oe, _, info = st.run(x, r, ns=2, thin=2); e = oe.mean(0) / L
print(a[1:8], f"E {e.mean():.5f} +- {e.std(ddof=1) / nc ** .5:.5f} var/L {oe.var() / L:.3f} gap {inf['gap']:.3f} unpaired {inf['unpaired']}", flush=True); st.save(a[1], x=x, it=0)
