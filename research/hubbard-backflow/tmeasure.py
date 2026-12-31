"""Energy of a saved tbf state from independent chains: tmeasure.py state.npz chains samples thin burn seed [U t2]. Starts from random configurations; reports halves and R-hat."""
import sys, time, numpy as np, hubbf as H, cbf, tbf
st, d = (cbf if 'kind' in np.load(sys.argv[1]).files else tbf).load(sys.argv[1]); nc, ns, thin, burn, seed = map(int, sys.argv[2:7]); L = st.geo.L
if len(sys.argv) > 7: st.U, st.t2 = map(float, (sys.argv[7:] + [str(getattr(st, "t2", 0))])[:2])
x = H.random_conf(st.geo.lat, nc, st.N // 2, st.N // 2, seed); r = H.seeds(nc, seed); t = time.time()
st.run(x, r, burn=burn, eloc=False); tb = time.time() - t; oc, oe, ol, info = st.run(x, r, ns=ns, thin=thin); e = oe / L; m, s, s0 = H.blockerr(e)
h = np.concatenate([e[:ns // 2], e[ns // 2:2 * (ns // 2)]], 1); W = h.var(0, ddof=1).mean(); Rh = np.sqrt((ns // 2 - 1) / (ns // 2) + h.mean(0).var(ddof=1) / W)
q = e.reshape(ns, nc)[: ns // 4 * 4].reshape(4, -1, nc).mean(1); D = (oc == 3).sum(2).mean() / L; print(f"{sys.argv[1]} U {st.U:g} t2 {getattr(st, 't2', 0):g} it {int(d.get('it', 0))} E/site {m:.6f} +- {s:.6f} var/L {oe.var() / L:.4f} Rhat {Rh:.4f} tau {(s / s0) ** 2:.1f} quarters", " ".join(f"{a:.5f}({b * 1e5:.0f})" for a, b in zip(q.mean(1), q.std(1, ddof=1) / np.sqrt(nc))), f"D {D:.5f} n {oe.size} burn {tb:.0f}s total {time.time() - t:.0f}s", info)
