"""Do chains started from extreme arrangements come back to the same distribution? crowded.py state sweeps (after the test of the same name for the 8x48 state)
starts: all electrons packed as pairs into one end; all holes in one block with a Neel pattern elsewhere; up and down spins in separate halves; random"""
import sys, numpy as np, hubbf as H, cbf, rbf
st, z = cbf.load(sys.argv[1]); ns = int(sys.argv[2]) // 10; l = st.geo.lat; L = st.geo.L; n = st.N // 2; nc = 24; order = np.lexsort((l.x, l.y)); S = {}
c = np.zeros(L, np.int8); c[order[:n]] = 3; S["packed pairs"] = c
c = np.zeros(L, np.int8); s = order[:2 * n]; c[s] = np.where((l.x[s] + l.y[s]) % 2, 1, 2); d = (c == 1).sum() - n; w = np.where(c == (1 if d > 0 else 2))[0][:abs(d)]; c[w] = 3 - c[w]; S["holes in one block"] = c
c = np.zeros(L, np.int8); c[order[:n]] = 1; c[order[-n:]] |= 2; S["spins apart"] = c
for k in [*S, "random"]:
    x = np.repeat(S[k][None], nc, 0) if k in S else H.random_conf(l, nc, n, n, 3); r = H.seeds(nc, 21); run = st.run if "coef" not in z else (lambda x, r, F=rbf.load(sys.argv[1]), **k: F[1].run(F[2], F[3], x, r, **k)); _, _, l0, _ = run(x.copy(), r.copy(), ns=1, thin=0, eloc=False); _, oe, ol, i = run(x, r, ns=ns, thin=10); h = ns // 2; q = oe.mean(1) / L; E = oe[h:].mean(0) / L; P = ol[h:].mean(0)
    print(f"{sys.argv[1]} {k:18s} start log psi {np.ravel(l0).min():9.1f} | after 10, 30, 100 sweeps E {q[0]:.4f} {q[2]:.4f} {q[9]:.4f} log psi {ol[0].mean():.1f} {ol[2].mean():.1f} {ol[9].mean():.1f} | second half E {E.mean():.5f} +- {E.std(ddof=1) / nc ** .5:.5f} log psi {P.mean():.2f} +- {P.std(ddof=1) / nc ** .5:.2f}, highest chain mean {P.max():.2f}, highest seen {ol.max():.1f}", flush=True)
