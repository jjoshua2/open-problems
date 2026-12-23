"""Engine against NetKet's Hamiltonian and an independent determinant on 4x4, 2+2 electrons (all 14400 configurations), run in the verifier's environment."""
import numpy as np, netket as nk, sys, hubbf as H
rng = np.random.default_rng(3)
def main(K, single):
    lat = H.Lattice(4, 4, K); L = 16; N = 16; nup = ndn = 2
    W = rng.normal(size=(2, L, lat.E, N)) * np.where(np.arange(lat.E) < 4, 1, .3)[None, None, :, None]
    sy = lambda a: .1 * (a + a.T); st = H.State(lat, W, sy(rng.normal(size=(L, L))), sy(rng.normal(size=(L, L))), sy(rng.normal(size=(L, L))))
    hi = nk.hilbert.SpinOrbitalFermions(L, s=1/2, n_fermions_per_spin=(ndn, nup)); g = nk.graph.Graph(edges=[(i, int(lat.nn[i, d])) for i in range(L) for d in (0, 2)])
    assert g.n_edges == 32; ham = nk.operator.FermiHubbardJax(hi, t=1.0, U=8.0, graph=g) if hasattr(nk.operator, "FermiHubbardJax") else nk.operator.FermiHubbard(hi, t=1.0, U=8.0, graph=g)
    X = np.asarray(hi.all_states()); conf = (X[:, L:] + 2 * X[:, :L]).astype(np.int8); sp = ham.to_sparse()
    e, l, sg, G, bad = st.evaluate(conf, single=single, G=True)
    # independent wave function
    def psi(c):
        up = c & 1; dn = c >> 1; rows = []
        for t, pres in ((0, up), (1, 1 - dn)):
            for i in np.where(pres)[0]:
                o = (c[i] == 3) if t == 0 else (c[i] == 0); fl = any(c[j] == (0, 3)[t] for j in lat.nn[i]); r = W[t, i, 2 * o + fl].copy()
                for d in range(K): r += W[t, i, 4 + 8 * d + 4 * o + c[lat.nb[i, d]]]
                rows.append(r)
        q = (up + dn - 1.); s = up * 1. - dn; p = q * q; M = np.array(rows); return np.linalg.det(M) * np.exp(.5 * (q @ st.w @ q + s @ st.u @ s + p @ st.v @ p)) * (-1) ** (np.where(dn == 0)[0].sum() % 2)
    v = np.array([psi(c) for c in conf]); v2 = sg * np.exp(l); print("psi rel err", np.abs(v / v2 - 1).max())
    eref = (sp @ v) / v; m = np.abs(v) > 1e-9 * np.abs(v).max(); print("eloc err max", np.abs(e - eref)[m].max(), "of", np.abs(eref)[m].max())
    E = v @ (sp @ v) / (v @ v); print("exact <H>", E)
    nc = 256; c = H.random_conf(lat, nc, nup, ndn, 1); oc, oe, ol, info = st.run(c, H.seeds(nc, 5), seeded=False, burn=100, ns=2000, thin=2, single=single)
    m, s1, s2 = H.blockerr(oe); print("sampled", m, "+-", s1, s2, "acc, drift, bad", info, "z", (m - E) / s1)
    # derivative check
    k = 1234; dW = rng.normal(size=W.shape); h = 1e-6; lp = lambda W: H.State(lat, W, st.w, st.u, st.v).evaluate(conf[k:k+1])[1][0]; out = np.zeros(1)
    H.lib.jvp(H.C(L), H.C(N), H.C(K), H.P(lat.nn), H.P(lat.nb), H.C(1), H.P(conf[k:k+1].copy()), H.P(G[k:k+1].copy()), H.P(dW), H.P(out)); print("jvp", out[0], (lp(W + h * dW) - lp(W - h * dW)) / 2 / h)
    if not single:
        n = 40; idx = rng.choice(len(conf), n); cc = conf[idx].copy(); g = G[idx].copy(); Z = rng.normal(size=(2 * L, N)); cf = rng.normal(size=(2, L, lat.E)); T = np.zeros((n, n)); T2 = np.zeros((n, n)); T1 = np.zeros((n, n))
        a = (H.C(L), H.C(N), H.C(K), H.P(lat.nn), H.P(lat.nb), H.C(n), H.P(cc), H.P(g)); H.lib.gram(*a, H.P(cf), H.D(1), H.D(0), H.P(T)); H.lib.gram(*a, H.P(cf), H.D(0), H.D(1), H.P(T1))
        O = np.zeros((n,) + W.shape)
        for z in range(n): y = np.zeros(n); y[z] = 1; H.lib.vjp(*a, H.P(y), H.P(O[z]))
        ref = O.reshape(n, -1) @ O.reshape(n, -1).T; print("gram W", np.abs(T - ref).max() / np.abs(ref).max())
        OZ = np.zeros((n, 2, L, N)); 
        for e in range(lat.E): np.add.at(OZ, (slice(None), slice(None), lat.sitee[:, e]), O[:, :, :, e] * cf[None, :, :, e, None])
        ref = OZ.reshape(n, -1) @ OZ.reshape(n, -1).T; print("gram Z", np.abs(T1 - ref).max() / np.abs(ref).max())
        out = np.zeros((n, 2 * L, lat.E), np.float32); H.lib.coefgrad(*a, H.P(Z), H.P(out)); ref = np.einsum("ztiem,tiem->ztie", O, Z.reshape(2, L, N)[:, lat.sitee]); print("coef", np.abs(out.reshape(ref.shape) - ref).max() / np.abs(ref).max())
main(int(sys.argv[1]), sys.argv[2] == "single")
