"""Do chains started from extreme arrangements come back to the same distribution? crowded.py state sweeps
starts: all electrons packed as pairs into one end; all holes in one block with a Neel pattern elsewhere; up and down spins in separate halves; random"""
import sys, numpy as np, hubbf as H, pbf, fast
st, d = pbf.load(sys.argv[1]); Q = fast.Resp(st, (.4,), 1); C, C0 = d["coef"], float(d["c0"]); ns = int(sys.argv[2]) // 10; fast.lib.setfloor(__import__('ctypes').c_double(float(sys.argv[3]))); g = st.geo; l = g.lat; L = g.L; n = st.N[0]; nc = 16; order = np.lexsort((l.x, l.y)); rng = np.random.default_rng(5); S = {}
c = np.zeros(L, np.int8); c[order[:n]] = 3; S["packed pairs"] = c
c = np.zeros(L, np.int8); s = order[:2 * n]; c[s] = np.where((l.x[s] + l.y[s]) % 2, 1, 2); d = (c == 1).sum() - n; w = np.where(c == (1 if d > 0 else 2))[0][:abs(d)]; c[w] = 3 - c[w]; S["holes in one block"] = c
c = np.zeros(L, np.int8); c[order[:n]] = 1; c[order[-n:]] |= 2; S["spins apart"] = c
R = {}
def shake(X, n=40):          # n random hops per chain: the exact arrangements make the determinant singular
    for c in X:
        k = 0
        while k < n: i, t = rng.integers(L), rng.integers(2); j = g.nn[i, rng.integers(4)]; ok = (c[i] >> t & 1) and not (c[j] >> t & 1); k += ok; c[i] ^= ok << t; c[j] ^= ok << t
    return X
for k in [*S, "random"]:
    x = shake(np.repeat(S[k][None], nc, 0)) if k in S else H.random_conf(l, nc, *st.N, 3); r = H.seeds(nc, 21 + len(R)); _, e0, l0, _ = Q.run(C, C0, x[:1].copy(), r[:1].copy(), ns=1, thin=0); e0, l0 = e0[0], l0[0]; _, oe, ol, i = Q.run32(C, C0, x, r, ns=ns, thin=10); h = ns // 2; R[k] = (oe[h:].mean(0) / L, ol[h:].mean(0)); q = oe.mean(1) / L
    print(f"{k:20s} start E {e0[0] / L:+.3f} log psi {l0[0]:9.1f} | after 10, 30, 100 sweeps E {q[0]:.4f} {q[2]:.4f} {q[9]:.4f} log psi {ol[0].mean():.1f} {ol[2].mean():.1f} {ol[9].mean():.1f} | second half E {R[k][0].mean():.5f} +- {R[k][0].std(ddof=1) / nc ** .5:.5f} log psi {R[k][1].mean():.2f} +- {R[k][1].std(ddof=1) / nc ** .5:.2f}, highest chain mean {R[k][1].max():.2f}, highest seen {ol.max():.1f}", flush=True)
