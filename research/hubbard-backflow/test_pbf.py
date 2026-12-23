"""pbf.cpp against NetKet's Hamiltonian and an independent determinant: 4x4, 2+2 electrons, all configurations; derivatives by finite differences; symmetry of a stripe state."""
import numpy as np, netket as nk, sys, pbf, hubbf as H, start
rng = np.random.default_rng(3); MIX = len(sys.argv) > 3; g = pbf.Geo(4, 4, 4, 2, 2, int(MIX)); L = 16; n = 2; nrm = rng.normal; sy = lambda a: .1 * (a + a.T)
k = dict(B=nrm(size=(2, L, g.KB))[..., None, None] * (1 + (.5 * nrm(size=(2, L, g.KB, 2, 4)) if len(sys.argv) > 2 else np.zeros((1, 1, 1, 2, 4)))), h0=.5 * nrm(size=(2, L, 4)), h=.2 * nrm(size=(2, L, g.K, 4, 4)), w=sy(nrm(size=(L, L))), u=sy(nrm(size=(L, L))), v=sy(nrm(size=(L, L))), t0=.3 * nrm(size=(L, 4)), t=.05 * nrm(size=(L, g.K, 4, 4)), cn=.1 * nrm(size=375))
k.update(e0=.3 * nrm(size=(2, L, 4)), e=.1 * nrm(size=(2, L, g.K, 4, 4))) if MIX else None; Phi = [nrm(size=(2 * L, 2 * n))] if MIX else [nrm(size=(L, n)), nrm(size=(L, n))]; st = pbf.PState(g, n, n, Phi, **k); print("K, KB", g.K, g.KB)
hi = nk.hilbert.SpinOrbitalFermions(L, s=1/2, n_fermions_per_spin=(n, n)); gr = nk.graph.Graph(edges=[(i, int(g.nn[i, d])) for i in range(L) for d in (0, 2)]); sp = nk.operator.FermiHubbardJax(hi, t=1.0, U=8.0, graph=gr).to_sparse()
X = np.asarray(hi.all_states()); conf = (X[:, L:] + 2 * X[:, :L]).astype(np.int8)
def cnt(c, i): y = c[g.nn[i]]; one = c[i] in (1, 2); return k['cn'][(((2 if one else int(c[i] == 3)) * 5 + (y == 3).sum()) * 5 + (y == 0).sum()) * 5 + ((y == c[i]).sum() if one else 0)]
def psi(c):
    r = 1.0; o = np.stack([c & 1, c >> 1]); Rw = []
    for t in (0, 1):
        D = np.exp([k["h0"][t, a, c[a]] + sum(k["h"][t, a, d, c[a], c[g.nb[a, d]]] for d in range(g.K)) for a in range(L)]); Bm = np.zeros((L, L)); [np.add.at(Bm, (np.arange(L), g.nbB[:, d]), np.broadcast_to(k["B"], (2, L, g.KB, 2, 4))[t, np.arange(L), d, (c == 3) * 1, c[g.nbB[:, d]]]) for d in range(g.KB)]
        if MIX: X_ = np.array([k["e0"][t, a, c[a]] + sum(k["e"][t, a, d, c[a], c[g.nb[a, d]]] for d in range(g.K)) for a in range(L)]); Rw.append(((Bm * D) @ Phi[0][t * L:(t + 1) * L] + (Bm * D * X_) @ Phi[0][(1 - t) * L:(2 - t) * L])[o[t] > 0])
        else: r *= np.linalg.det(((Bm * D) @ Phi[t])[o[t] > 0])
    if MIX: r = np.linalg.det(np.concatenate(Rw))
    q, s = o.sum(0) - 1., o[0] * 1. - o[1]; p = q * q; return r * np.exp(.5 * (q @ k["w"] @ q + s @ k["u"] @ s + p @ k["v"] @ p) + sum(cnt(c, a) + k["t0"][a, c[a]] + sum(k["t"][a, d, c[a], c[g.nb[a, d]]] for d in range(g.K)) for a in range(L)))
sub = rng.choice(len(conf), 1500, replace=False) if len(sys.argv) > 1 else np.arange(len(conf)); e, l, sg, _, bad = st.evaluate(conf); v2 = sg * np.exp(l - l.max()); v = np.array([psi(conf[i]) for i in sub]) * np.exp(-l.max())
print("psi rel err", np.abs(v / v2[sub] - 1).max()); er = (sp @ v2) / v2; print("eloc rel err", (np.abs(e - er) / np.maximum(1, abs(er))).max()); E = v2 @ (sp @ v2) / (v2 @ v2)
for single in (False, True):
    nc = 256; oc, oe, ol, info = st.run(H.random_conf(g.lat, nc, n, n, 1), H.seeds(nc, 5), seeded=False, burn=200, ns=int(sys.argv[4]) if len(sys.argv) > 4 else 1500, thin=4, single=single); m, s1, s2 = H.blockerr(oe); print("exact", E, "sampled", m, "+-", s1, "z", (m - E) / s1, info)
for ties in (dict(tieB="stripe", tieH="stripe", tieT="stripe", tieJ="stripe", gate=True), dict(gate=len(sys.argv) > 2)):
    c, sc = pbf.tie(g, **ties); cc = conf[rng.choice(len(conf), 6)]; O = st.evaluate(cc, c, np.ones(c["n"]))[3]; worst = {}
    for q, (a, b) in c["ranges"].items():
        d = np.zeros(c["n"]); d[a:b] = rng.normal(size=b - a); h = 1e-5; f = []
        for x in (h, -h): s2 = st.updated(c, x * d); OO = np.append(d, 0)[c["O"]] * c["sO"]; s2.Phi = [p + x * d_ @ p for p, d_ in zip(st.Phi, [OO.reshape(2 * L, -1)] if MIX else OO)]; f.append(s2.evaluate(cc)[1])
        worst[q] = float(np.abs((f[0] - f[1]) / 2 / h - O @ d).max() / np.abs(O @ d).max())
    print({q: b - a for q, (a, b) in c["ranges"].items()}, "derivative rel err", {q: f"{x:.1e}" for q, x in worst.items()})
s, gap = pbf.start(6, 16, 42, 8, start.FIT[126], mix=int(MIX)); c = H.random_conf(s.geo.lat, 5, 42, 42, 1); base = s.evaluate(c)[1]
for i, (m, f) in enumerate(s.geo.gen): y = np.empty_like(c); y[:, m] = c; y = np.array([0, 2, 1, 3], np.int8)[y] if f else y; print("symmetry", i, np.abs(s.evaluate(y)[1] - base).max(), end="; ")
print("gaps", gap)
