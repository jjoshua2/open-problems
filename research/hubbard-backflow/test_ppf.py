"""ppf.cpp on 4x4 with 2+2 electrons: amplitudes, local energies, updates, derivatives, and the determinant limit."""
import itertools, sys, numpy as np, cbf, ppf, hubbf as H
rng = np.random.default_rng(4); nrm = rng.normal; L = 16; ok = True
def check(name, x, lim): global ok; ok &= bool(x < lim); print(f"{name}: {x:.2e} (limit {lim:g}) {'ok' if x < lim else 'FAIL'}", flush=True)
occ = [sum(1 << i for i in c) for c in itertools.combinations(range(L), 2)]; bits = np.array([[u | d << L for d in occ] for u in occ]).ravel(); index = {int(b): k for k, b in enumerate(bits)}
conf = np.array([[(b >> i & 1) + 2 * (b >> (L + i) & 1) for i in range(L)] for b in bits], np.int8); g = cbf.Geo(4, 4, 4, 0, 2); sy = lambda: (lambda a: .1 * (a + a.T))(nrm(size=(L, L))); SW = np.array([0, 2, 1, 3])
b = cbf.State(g, 4, nrm(size=(2 * L, 4)), nrm(size=g.KB), f0=.4 * nrm(size=1024), fm=.4 * nrm(size=1024), hop=.3 * nrm(size=(4, 4, 4)), kap=.4 * nrm(size=(5, 2, 4)), ja=.2 * nrm(size=1024), prof=nrm(size=L), w=sy(), u=sy(), v=sy(), t2=-.35); F = nrm(size=(2 * L, 2 * L)); F = F - F.T; st = ppf.State(b, F)
def amp(c):
    c = c.astype(int); B = np.zeros((32, 32)); E = np.zeros((32, 32))
    for t in (0, 1):
        z = SW[c] if t else c
        for i in range(L):
            k = z[i] + sum(4 ** (d + 1) * z[g.nn[i, d]] for d in range(4)); D = np.exp(b.f0[k]); a = t * L + i; E[a, a] += D; E[a, (1 - t) * L + i] += D * b.prof[i] * b.fm[k]
            for d in range(4): j = g.nn[i, d]; E[a, t * L + j] += D * b.hop[d, z[i], z[j]]
            for d in range(g.KB): j = g.nbB[i, d]; B[a, t * L + j] += b.b[d] + (b.kap[d, int(c[i] == 3), z[j]] if d < 5 else 0)
    o = np.stack([c & 1, c >> 1]); q, s = o.sum(0) - 1., o[0] * 1. - o[1]; p = q * q; J = sum(b.ja[c[i] + sum(4 ** (d + 1) * c[g.nn[i, d]] for d in range(4))] for i in range(L)); R = (B @ E)[o.ravel() > 0]; A = R @ F @ R.T
    return (A[0, 1] * A[2, 3] - A[0, 2] * A[1, 3] + A[0, 3] * A[1, 2]) * np.exp(.5 * (q @ b.w @ q + s @ b.u @ s + p @ b.v @ p) + J)
psi = np.array([amp(c) for c in conf]); e, l, sg, _, bad = st.evaluate(conf); check("psi", np.abs(sg * np.exp(l) / psi - 1).max(), 1e-7); Hp = 8.0 * (conf == 3).sum(1) * psi
for z, bb in enumerate(map(int, bits)):
    for t in (0, 1):
        for i in range(L):
            if not bb >> (t * L + i) & 1: continue
            for j, hp in [(q, 1.0) for q in g.nn[i]] + [(q, b.t2) for q in b.dg[i]]:
                x, y = t * L + i, t * L + int(j)
                if bb >> y & 1: continue
                lo, hi = min(x, y), max(x, y); par = bin(bb >> (lo + 1) & ((1 << (hi - lo - 1)) - 1)).count("1"); Hp[z] -= hp * (-1) ** par * psi[index[bb ^ (1 << x) ^ (1 << y)]]
er = Hp / psi; check("local energy", (np.abs(e - er) / np.maximum(1, abs(er))).max(), 1e-6)
_, _, _, info = st.run(H.random_conf(g.lat, 64, 2, 2, 9), H.seeds(64, 9), ns=20, every=20, single=False); check("drift of fast updates, 20 sweeps", info[1], 1e-6)
w = psi ** 2 / (psi @ psi); n = 30000; x = conf[rng.choice(len(conf), n, p=w)].copy(); st.run(x, H.seeds(n, 7), burn=3, ns=0, eloc=False, every=1000); ix = np.array([index[int(sum(int(v & 1) << i | int(v >> 1) << (L + i) for i, v in enumerate(c)))] for c in x]); cnt = np.bincount(ix, minlength=len(conf)); big = w * n > 10; check("stays exact after 3 sweeps, chi2/dof", ((cnt - w * n) ** 2 / (w * n))[big].mean(), 1.35)
d = nrm(size=(2, 32, 32)); d = d - d.transpose(0, 2, 1); cc = conf[pick] if (pick := rng.choice(len(conf), 8, p=w)) is not None else None; O = st.evaluate(cc, d)[3]; h = 1e-5; fd = np.stack([(ppf.State(b, F + h * q).evaluate(cc)[1] - ppf.State(b, F - h * q).evaluate(cc)[1]) / 2 / h for q in d], 1); check("derivative", np.abs(O - fd).max() / np.abs(fd).max(), 1e-5)
cls = cbf.classes(g); _, O3, _ = st.derivatives(cc, cls, d); x = nrm(size=(6, O3.shape[1])); x /= np.linalg.norm(x, axis=1)[:, None]; fd = np.stack([(st.updated(cls, h * q, d).evaluate(cc)[1] - st.updated(cls, -h * q, d).evaluate(cc)[1]) / 2 / h for q in x], 1); check("derivatives of all tables", np.abs(O3 @ x.T - fd).max() / np.abs(fd).max(), 1e-5)
s, D = cbf.load("states/a16_ext.npz"); c = D["x"][:6].copy(); r = ppf.State(s, ppf.slater(s.Phi)); e0, l0 = s.evaluate(c)[:2]; e1, l1 = r.evaluate(c)[:2]; check("determinant limit, 6x16: log psi", np.abs(np.diff(l1 - l0)).max(), 1e-6); check("energy", np.abs(e1 - e0).max(), 1e-5)
_, es, ls, info = r.run(c.copy(), H.seeds(6, 3), ns=8, every=8); _, ed, ld, _ = r.run(c.copy(), H.seeds(6, 3), ns=8, every=8, single=False); check("single precision, 6x16: drift", info[1], 1e-2); check("energy against double", np.abs(es - ed)[:4].max(), 1e-2)
print("ALL OK" if ok else "FAILED"); sys.exit(not ok)
