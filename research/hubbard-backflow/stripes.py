"""Which stripe period and which filling per momentum along x is best? stripes.py state.npz t' lam:ly:n0,n1,n2,n3 ... : tables fixed, orbitals restriped, each candidate measured on the given cell"""
import sys, numpy as np, cbf, restripe as R, hubbf as H, symcheck
st, _ = cbf.load(sys.argv[1]); t2 = float(sys.argv[2])
for c in sys.argv[3:]:
    lam, ly, n = c.split(":"); lam, ly = int(lam), int(ly); n = [int(q) for q in n.split(",")]; nel = n[0] + 2 * sum(n[1:-1]) + n[-1]; s = R.make(st, 6, ly, nel, lam, t2, counts=n); L = s.geo.L
    x = H.random_conf(s.geo.lat, 128, (nel + 1) // 2, nel // 2, 1); r = H.seeds(128, 1); s.run(x, r, burn=60, eloc=False); _, oe, _, _ = s.run(x, r, ns=8, thin=2); e = oe / L
    print(f"{sys.argv[1].split('/')[-1]} t' {t2} lam {lam} 6x{ly} N {nel} n {n}: {e.mean():.4f}({e.mean(0).std(ddof=1) / 128 ** .5 * 1e4:.0f}) var {oe.var() / L:.3f} broken {symcheck.broken(s).max()}", flush=True)
