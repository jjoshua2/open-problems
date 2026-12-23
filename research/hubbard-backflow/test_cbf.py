"""cbf.cpp on 4x4 with 2+2 electrons, all 14400 configurations: psi against a separate determinant, local energies against a Jordan-Wigner
Hamiltonian built here, sampled against exact energy, derivatives, symmetry. test_cbf.py full | nokernel"""
import itertools, os, sys, numpy as np, cbf, tbf, hubbf as H
mode = sys.argv[1]; rng = np.random.default_rng(3); nrm = rng.normal; L = 16; ok = True
def check(name, x, lim): global ok; ok &= bool(x < lim); print(f"{name}: {x:.2e} (limit {lim:g}) {'ok' if x < lim else 'FAIL'}", flush=True)
occ = [sum(1 << i for i in c) for c in itertools.combinations(range(L), 2)]; bits = np.array([[u | d << L] for u in occ for d in occ]).ravel(); index = {int(b): k for k, b in enumerate(bits)}
conf = np.array([[(b >> i & 1) + 2 * (b >> (L + i) & 1) for i in range(L)] for b in bits], np.int8); g = cbf.Geo(4, 4, 4, 0, 2); sy = lambda: (lambda a: .1 * (a + a.T))(nrm(size=(L, L)))
st = cbf.State(g, 4, nrm(size=(2 * L, 4)), nrm(size=g.KB), f0=.4 * nrm(size=1024), fm=.4 * nrm(size=1024), hop=.3 * nrm(size=(4, 4, 4)), kap=(mode == "full") * .4 * nrm(size=(5, 2, 4)), ja=.2 * nrm(size=1024), prof=nrm(size=L), w=sy(), u=sy(), v=sy(), t2=-0.35)
SW = np.array([0, 2, 1, 3])
def amp(c):
    c = c.astype(int)
    B = np.zeros((32, 32)); E = np.zeros((32, 32))
    for t in (0, 1):
        z = SW[c] if t else c
        for i in range(L):
            k = z[i] + sum(4 ** (d + 1) * z[g.nn[i, d]] for d in range(4)); D = np.exp(st.f0[k]); a = t * L + i; E[a, a] += D; E[a, (1 - t) * L + i] += D * st.prof[i] * st.fm[k]
            for d in range(4): j = g.nn[i, d]; E[a, t * L + j] += D * st.hop[d, z[i], z[j]]
            for d in range(g.KB): j = g.nbB[i, d]; B[a, t * L + j] += st.b[d] + (st.kap[d, int(c[i] == 3), z[j]] if d < 5 else 0)
    o = np.stack([c & 1, c >> 1]); q, s = o.sum(0) - 1., o[0] * 1. - o[1]; p = q * q; J = sum(st.ja[c[i] + sum(4 ** (d + 1) * c[g.nn[i, d]] for d in range(4))] for i in range(L))
    return np.linalg.det((B @ E @ st.Phi)[o.ravel() > 0]) * np.exp(.5 * (q @ st.w @ q + s @ st.u @ s + p @ st.v @ p) + J)
psi = np.array([amp(c) for c in conf]); e, l, sg, _, bad = st.evaluate(conf); check("psi", np.abs(sg * np.exp(l) / psi - 1).max(), 1e-6); Hp = 8.0 * (conf == 3).sum(1) * psi
for z, b in enumerate(map(int, bits)):
    for t in (0, 1):
        for i in range(L):
            if not b >> (t * L + i) & 1: continue
            for j, tt in [(j, 1.0) for j in g.nn[i]] + [(j, st.t2) for j in st.nd[i]]:
                a_, b_ = t * L + i, t * L + int(j)
                if b >> b_ & 1: continue
                lo, hi = min(a_, b_), max(a_, b_); par = bin(b >> (lo + 1) & ((1 << (hi - lo - 1)) - 1)).count("1"); Hp[z] -= tt * (-1) ** par * psi[index[b ^ (1 << a_) ^ (1 << b_)]]
er = Hp / psi; check("local energy", (np.abs(e - er) / np.maximum(1, abs(er))).max(), 1e-5); E = psi @ Hp / (psi @ psi)
_, _, ol, info = st.run(H.random_conf(g.lat, 64, 2, 2, 9), H.seeds(64, 9), ns=20, every=20, single=False); check("drift of fast updates, 20 sweeps", info[1], 1e-6)
w = psi ** 2 / (psi @ psi); n = 30000; at = {c.tobytes(): i for i, c in enumerate(conf)}     # chains started from the exact distribution must stay on it (single states can hold a third of the weight here, so chains from random starts mix slowly)
for sweeps in (1, 8): x = conf[rng.choice(len(conf), n, p=w)].copy(); st.run(x, H.seeds(n, 100 + sweeps), burn=sweeps, ns=0, eloc=False, every=1000); ix = np.array([at[c.tobytes()] for c in x]); cnt = np.bincount(ix, minlength=len(conf)); big = w * n > 10; check(f"stays exact after {sweeps} sweeps, chi2/dof over {big.sum()} states", ((cnt - w * n) ** 2 / (w * n))[big].mean(), 1.35); check("energy, sigmas", abs(er[ix].mean() - E) / er[ix].std() * np.sqrt(n), 4)
c = cbf.classes(g); cc = conf[rng.choice(len(conf), 6)]; O = st.evaluate(cc, c)[3]; names = ("b", "f0", "fm", "hop", "kap", "ja", "O", "J"); print({k: c["r" + k][1] - c["r" + k][0] for k in names})
for k in names: a, b = c["r" + k]; d = np.zeros(c["n"]); d[a:b] = nrm(size=b - a); h = 1e-5; f = [st.updated(c, x * d, ortho=False).evaluate(cc)[1] for x in (h, -h)]; check("derivative " + k, np.abs((f[0] - f[1]) / 2 / h - O @ d).max() / np.abs(O @ d).max(), 1e-3)
s0 = tbf.start(6, 16, 84, 8)[0]; s = cbf.lift(s0); G = s.geo; x = H.random_conf(G.lat, 5, 42, 42, 1); check("lifted state", np.abs(np.diff(s.evaluate(x)[1] - s0.evaluate(x)[1])).max(), 1e-8); check("lifted energy", np.abs(s.evaluate(x)[0] - s0.evaluate(x)[0]).max(), 1e-5)
c = cbf.classes(G); s = s.updated(c, .01 * nrm(size=c["n"])); base = s.evaluate(x)[1]; print("6x16 parameters", c["n"])
for i, (f, sw, _) in enumerate(G.sym): y = np.empty_like(x); y[:, f] = x; y = tbf.FL.astype(np.int8)[y] if sw else y; check(f"symmetry {i}", np.abs(s.evaluate(y)[1] - base).max(), 1e-7)
print("ALL OK" if ok else "FAILED"); sys.exit(not ok)
