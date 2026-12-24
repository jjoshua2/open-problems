"""Which operator should the factor be made of?  Reweights one stored sample (scan.py) to factors made of S.S with couplings (1, c2, c3) on the first three neighbours.
python kernels.py cell host.npz scan_T.npz c2,c3 [c2,c3 ...]"""
import sys, time, numpy as np, pair, cells, second
name = sys.argv[1]; f = np.load(sys.argv[2])["f"]; z = np.load(sys.argv[3]); X = z["X"]; tw = list(z["tw"]); C = 64; F0 = np.sqrt(second.F2(z["T"][:, -1], *tw)**2 + tw[6]**2)
for a in sys.argv[4:]:
    c2, c3 = map(float, a.split(",")); t0 = time.time(); L, M, b, K, H = cells.kernel(name, c2, c3); c = pair.Cell(L * M, b, K, f); c.H = H; T = second.table2(c, second.near(c, -1), X); o = T[:, -1]; m, w = np.median(o[:, 0]), np.median(o[:, 2]); k = 6 * np.median(np.abs(o[:, 2] - w)); q = 2 * np.median(o[:, 1]); t = list(tw); t[1], t[4] = m, w
    r = second.tune(c, T, X, t, C, start=[.4, m, np.log(q), .03, np.log(k)], F0=F0, it=12); r2 = second.tune(c, T, X, t, C, start=[r[0][0], m, np.log(r[0][2]), r[0][3], np.log(r[0][7])], free=(0, 2, 3, 4), F0=F0, it=8); print(a, "%.6f(%.6f) eff %.2f" % r[1:], "| all %.6f(%.6f) eff %.2f" % r2[1:], np.round(r2[0], 4), f"{time.time()-t0:.0f} s", flush=True)
