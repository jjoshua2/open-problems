"""tbf.cpp on 4x4 with 2+2 electrons, all 14400 configurations: psi against a separate determinant, local energies against a
Jordan-Wigner Hamiltonian built here, sampled against exact energy, derivatives by finite differences, symmetry of a stripe state."""
import itertools, numpy as np, tbf, hubbf as H
rng = np.random.default_rng(3); nrm = rng.normal; L = 16; ok = True
def check(name, x, lim): global ok; ok &= bool(x < lim); print(f"{name}: {x:.2e} (limit {lim:g}) {'ok' if x < lim else 'FAIL'}")
occ = [sum(1 << i for i in c) for c in itertools.combinations(range(L), 2)]; bits = np.array([[u | d << L] for u in occ for d in occ]).ravel(); index = {int(b): k for k, b in enumerate(bits)}
conf = np.array([[(b >> i & 1) + 2 * (b >> (L + i) & 1) for i in range(L)] for b in bits], np.int8)
for rh in (0, 1):
    g = tbf.Geo(4, 4, 4, rh, 2); K = max(g.K, 1); sy = lambda: (lambda a: .1 * (a + a.T))(nrm(size=(L, L)))
    st = tbf.State(g, 4, nrm(size=(2 * L, 4)), B=nrm(size=(2, L, g.KB)), h0=.5 * nrm(size=(2, L, 4)), h=.2 * nrm(size=(2, L, K, 4, 4)), w=sy(), u=sy(), v=sy())
    psi = np.empty(len(conf)); Bm = np.zeros((2 * L, 2 * L))
    for t in (0, 1):
        for d in range(g.KB): np.add.at(Bm, (np.arange(L) + t * L, g.nbB[:, d] + t * L), st.B[t, :, d])
    for z, c in enumerate(conf):
        f = np.array([st.h0[t, a, c[a]] + sum(st.h[t, a, d, c[a], c[g.nb[a, d]]] for d in range(g.K)) for t in (0, 1) for a in range(L)]); o = np.stack([c & 1, c >> 1]); q, s = o.sum(0) - 1., o[0] * 1. - o[1]; p = q * q
        psi[z] = np.linalg.det(((Bm * np.exp(f)) @ st.Phi)[o.ravel() > 0]) * np.exp(.5 * (q @ st.w @ q + s @ st.u @ s + p @ st.v @ p))
    e, l, sg, _, bad = st.evaluate(conf); v = sg * np.exp(l); check("psi", np.abs(v / psi - 1).max(), 1e-6)
    Hp = 8.0 * (conf == 3).sum(1) * psi
    for z, b in enumerate(map(int, bits)):
        for t in (0, 1):
            for i in range(L):
                if not b >> (t * L + i) & 1: continue
                for j in g.nn[i]:
                    a_, b_ = t * L + i, t * L + int(j)
                    if b >> b_ & 1: continue
                    lo, hi = min(a_, b_), max(a_, b_); par = bin(b >> (lo + 1) & ((1 << (hi - lo - 1)) - 1)).count("1"); Hp[z] -= (-1) ** par * psi[index[b ^ (1 << a_) ^ (1 << b_)]]
    er = Hp / psi; check("local energy", (np.abs(e - er) / np.maximum(1, abs(er))).max(), 1e-5); E = psi @ Hp / (psi @ psi)
    for single in (False, True):
        oc, oe, ol, info = st.run(H.random_conf(g.lat, 256, 2, 2, 1), H.seeds(256, 5), burn=200, ns=1500, thin=4, single=single); m, s1, _ = H.blockerr(oe); print(f"exact {E:.4f} sampled {m:.4f} +- {s1:.4f}"); check("sampling, sigmas", abs(m - E) / s1, 4)
    c = tbf.classes(g); cc = conf[rng.choice(len(conf), 6)]; O = st.evaluate(cc, c)[3]; print({k: c["r" + k][1] - c["r" + k][0] for k in ("B", "h0", "h", "O", "J") if "r" + k in c})
    for k in ("B", "h0", "h", "O", "J"):
        if "r" + k not in c: continue
        a, b = c["r" + k]; d = np.zeros(c["n"]); d[a:b] = nrm(size=b - a); h = 1e-5; f = [st.updated(c, x * d, ortho=False).evaluate(cc)[1] for x in (h, -h)]; check("derivative " + k, np.abs((f[0] - f[1]) / 2 / h - O @ d).max() / np.abs(O @ d).max(), 1e-3)
s, gap = tbf.start(6, 16, 84, 8); g = s.geo; c = tbf.classes(g); s = s.updated(c, .003 * nrm(size=c["n"])); x = H.random_conf(g.lat, 5, 42, 42, 1); base = s.evaluate(x)[1]; print("6x16 gap", gap, "parameters", {k: c["r" + k] for k in ("B", "h0", "O", "J")})
for i, (f, sw, _) in enumerate(g.sym): y = np.empty_like(x); y[:, f] = x; y = tbf.FL.astype(np.int8)[y] if sw else y; check(f"symmetry {i}", np.abs(s.evaluate(y)[1] - base).max(), 1e-8)
print("ALL OK" if ok else "FAILED")
