"""First-order test of pairing: does a small paired admixture lower the energy of a trained determinant state?
pairslope.py state.npz chains samples field:gap,... channel,... For each channel, field f and extra one-body gap s, O = log psi(f) - log psi(0) on samples of the trained state, and
  dE = 2 cov(E_loc, O) / sites (energy change to first order in O),  rho = cov / sqrt(var E_loc var O),  spread = std of O (keep below about 0.5).
The energy that the best amount of O can gain is about rho^2 var(E_loc) / (sites x excitation energy of O)."""
import sys, time, numpy as np, cbf, ppf, pairscan, hubbf as H
def errors(f, chain, B=32):
    a = f(np.arange(len(chain))); j = np.array([f(np.flatnonzero(chain % B != b)) for b in range(B)]); return a, ((B - 1) * j.var(0)) ** .5
if __name__ == "__main__":
    st, D = cbf.load(sys.argv[1]); nc, ns = map(int, sys.argv[2:4]); L = st.geo.L; todo = [tuple(map(float, q.split(":"))) for q in sys.argv[4].split(",")]; names = sys.argv[5].split(","); h, a, e = pairscan.onebody(st); q = np.linalg.qr(st.Phi)[0]; Q = np.eye(2 * L) - q @ q.T
    ev = np.sort(np.concatenate([a, e])); print(sys.argv[1], "one-body levels around the Fermi level", ev[st.N - 4:st.N + 4].round(3), "width", round(ev[-1] - ev[0], 2), flush=True)
    x = np.tile(D["x"], (nc // len(D["x"]) + 1, 1))[:nc].astype(np.int8).copy(); t = time.time(); oc, oe, _, _ = st.run(x, H.seeds(nc, 78), burn=40, ns=ns, thin=3); X = oc.reshape(-1, L); E = oe.ravel(); chain = np.tile(np.arange(nc), ns); l0 = st.evaluate(X, eloc=False)[1]; print("std of E_loc", E.std(), "E", E.mean() / L, len(X), "configurations", round(time.time() - t, 1), "s", flush=True)
    for name, S in pairscan.channels(st.geo).items():
        if name in names:
            for f, s in todo:
                F, inf = ppf.pairfunction(h + s * Q, f * S, st.N); O = ppf.State(st, F).evaluate(X, eloc=False)[1] - l0
                def g(k): o = O[k] - O[k].mean(); v = E[k] - E[k].mean(); c = np.mean(o * v); return np.array([2 * c / L * 1e3, c / (o.std() * v.std())])
                m, r = errors(g, chain); print(f"{name:7s} extra gap {s:.1f} field {f:4.2f}: dE {m[0]:+8.4f} +- {r[0]:.4f} mE  rho {m[1]:+.4f} +- {r[1]:.4f}  spread {O.std():.3f}  largest gain {m[1]**2 * E.var() / L * 1e3:.4f} mE at excitation energy 1", flush=True)
