"""rbf.cpp on 4x4 with 2+2 electrons, all 14400 configurations: G and the operators against separate matrices, local energies of the full state against its amplitudes and a Jordan-Wigner Hamiltonian, features under H,
sampling from the exact distribution. test_rbf.py full | nokernel"""
import itertools, sys, numpy as np, cbf, rbf, hubbf as H
mode = sys.argv[1]; rng = np.random.default_rng(5); nrm = rng.normal; L = 16; ok = True
def check(name, x, lim): global ok; ok &= bool(x < lim); print(f"{name}: {x:.2e} (limit {lim:g}) {'ok' if x < lim else 'FAIL'}", flush=True)
occ = [sum(1 << i for i in c) for c in itertools.combinations(range(L), 2)]; bits = np.array([[u | d << L] for u in occ for d in occ]).ravel(); index = {int(b): k for k, b in enumerate(bits)}
conf = np.array([[(b >> i & 1) + 2 * (b >> (L + i) & 1) for i in range(L)] for b in bits], np.int8); g = cbf.Geo(4, 4, 2, 0, 2); sy = lambda: (lambda a: .1 * (a + a.T))(nrm(size=(L, L)))
st = cbf.State(g, 4, nrm(size=(2 * L, 4)), nrm(size=g.KB), f0=.4 * nrm(size=1024), fm=.4 * nrm(size=1024), hop=.3 * nrm(size=(4, 4, 4)), kap=(mode == "full") * .4 * nrm(size=(5, 2, 4)), ja=.2 * nrm(size=1024), prof=np.sign(nrm(size=L)), w=sy(), u=sy(), v=sy(), t2=-0.35)
SW = np.array([0, 2, 1, 3])
def Rmat(c):
    c = c.astype(int); B = np.zeros((32, 32)); E = np.zeros((32, 32))
    for t in (0, 1):
        z = SW[c] if t else c
        for i in range(L):
            k = z[i] + sum(4 ** (d + 1) * z[g.nn[i, d]] for d in range(4)); D = np.exp(st.f0[k]); a = t * L + i; E[a, a] += D; E[a, (1 - t) * L + i] += D * st.prof[i] * st.fm[k]
            for d in range(4): j = g.nn[i, d]; E[a, t * L + j] += D * st.hop[d, z[i], z[j]]
            for d in range(g.KB): j = g.nbB[i, d]; B[a, t * L + j] += st.b[d] + (st.kap[d, int(c[i] == 3), z[j]] if d < 5 else 0)
    return (B @ E)[np.r_[c & 1, c >> 1] > 0]
for diag, soft in ((False, 0.0), (True, 0.0), (False, 0.3), (False, -2.0)):
    R = rbf.Resp(st, .4, diag, soft); print('soft', soft); lab, K = R.labels(pos=True, iso=False); print("raw", R.P, "classes", K); c = nrm(size=K) * .05; coef = rbf.expand(c, lab); c0 = 1.0; cc = conf[rng.choice(len(conf), 8)]; F, _, _, _, _ = R.feat(cc, lab, K)
    # operators inserted into the determinant: det[R (1 + e1 K1 + e2 K2) Phi], the e1 e2 term is the ordered product, with K = g |i s><j s'| b
    s1 = {'oo': np.eye(2), 'zz': np.diag([1., -1]), 'xx': np.array([[0, 1.], [1, 0]]), 'yy': np.array([[0, -1.], [1, 0]])}; err = []; n_ = 0
    for q, x in enumerate(cc):
        Rm = Rmat(x); W0 = np.linalg.det(Rm @ st.Phi); f = np.zeros((R.ncl, R.nsh, rbf.NT)); sp = lambda i, m, j: sum(m[a, b] * np.outer(R.g[:, i + a * L], R.b[j + b * L]) for a in (0, 1) for b in (0, 1)); d2 = lambda A, B: sum(s * np.linalg.det(Rm @ (np.eye(32) + a * A + b * B) @ st.Phi) for s, a, b in ((1, 1, 1), (-1, 1, -1), (-1, -1, 1), (1, -1, -1))) / 4 / W0; et = st.prof
        import ctypes
        EV = lambda a, b: (5 if a == b else 6) if a in (1, 2) and b in (1, 2) else {(0, 0): 0, (0, 2): 1, (2, 2): 2, (0, 1): 3, (1, 2): 4}[tuple(sorted(({0: 0, 1: 1, 2: 1, 3: 2}[a], {0: 0, 1: 1, 2: 1, 3: 2}[b])))]
        for i in range(L):
            for d in range(R.q.ns):
                j = R.nbS[i, d]; o = f[R.ycl[i], R.shS[d]]; a, b = int(x[i]), int(x[j]); v = [d2(sp(i, s1['oo'], i), sp(j, s1['oo'], j)), d2(sp(i, s1['zz'], i), sp(j, s1['zz'], j)), et[i] * et[j] * d2(sp(i, s1['xx'], i), sp(j, s1['xx'], j)), -et[i] * et[j] * d2(sp(i, s1['yy'], i), sp(j, s1['yy'], j))]
                for e in range(4): o[7 * e + EV(a, b)] += v[e]
                if d:
                    up, dn = np.diag([1., 0]), np.diag([0, 1.]); tt = 4 * a + b; t2 = 4 * SW[a] + SW[b]; o[86 + tt] += d2(sp(i, up, j), sp(i, dn, i)); o[86 + t2] += d2(sp(i, dn, j), sp(i, up, i)); o[102 + tt] += d2(sp(i, up, j), sp(j, dn, j)); o[102 + t2] += d2(sp(i, dn, j), sp(j, up, j))
        ch = np.r_[0:28, 86:118]; full = np.zeros((R.ncl, R.nsh, rbf.NT)); m = lab >= 0; full.ravel()[m] = F[q][lab[m]]; err.append(np.abs(full[..., ch] - f[..., ch]).max() / np.abs(f[..., ch]).max())
    check("operators against inserted determinants", max(err), 1e-6)
    full = np.concatenate([R.run(coef, c0, conf.copy(), H.seeds(len(conf), 1), ns=1, thin=0, eloc=False)[2][0]]); F, Fh, e0, l0, bad = R.feat(conf, lab, K); a = c0 + F.astype(float) @ c
    if not soft: check("bracket", np.abs(np.abs(a) * np.exp(l0 - full) - 1).max(), 1e-3)
    _, _, s0, _, _ = st.evaluate(conf, eloc=False); rbf.grad(R, coef, c0, conf, cbf.classes(g, freeze=("O", "J")), np.zeros(R.P, np.int32), 1); a = s0 * R.sg * np.exp(full - l0); psi0 = s0 * np.exp(l0); psi = np.sign(a) * s0 * np.exp(full); big = np.abs(a) > 1e-3
    def ham(psi):
        Hp = 8.0 * (conf == 3).sum(1).reshape((-1,) + (1,) * (psi.ndim - 1)) * psi
        for z, b in enumerate(map(int, bits)):
            for t in (0, 1):
                for i in range(L):
                    if not b >> (t * L + i) & 1: continue
                    for j, h in [(j, 1.0) for j in g.nn[i]] + [(j, st.t2) for j in st.nd[i]]:
                        p, q = t * L + i, t * L + int(j)
                        if b >> q & 1: continue
                        lo, hi = min(p, q), max(p, q); par = bin(b >> (lo + 1) & ((1 << (hi - lo - 1)) - 1)).count("1"); Hp[z] -= h * (-1) ** par * psi[index[b ^ (1 << p) ^ (1 << q)]]
        return Hp
    pick = rng.choice(K, 40, replace=False); Y = ham(np.c_[psi, psi0, psi0[:, None] * F[:, pick]]); er = Y[:, 0] / psi; e = R.run(coef, c0, conf.copy(), H.seeds(len(conf), 1), ns=1, thin=0)[1][0]; check("local energy of the full state", (np.abs(e - er) / np.maximum(1, abs(er)))[big].max(), 1e-3); check("local energy of psi0", (np.abs(e0 - Y[:, 1] / psi0) / np.maximum(1, abs(e0))).max(), 1e-5)
    r = Y[:, 2:] / psi0[:, None]; check("features under H", (np.abs(Fh[:, pick] - r) / np.maximum(1, np.abs(r).max(0))).max(), 1e-4)
    _, _, ol, info = R.run(coef, c0, H.random_conf(g.lat, 64, 2, 2, 9), H.seeds(64, 9), ns=20, every=20); check("drift of fast updates, 20 sweeps", info[1], 1e-4)
    E = psi @ Y[:, 0] / (psi @ psi); w = psi ** 2 / (psi @ psi); n = 30000; at = {q.tobytes(): i for i, q in enumerate(conf)}
    for sweeps in (1, 8): x = conf[rng.choice(len(conf), n, p=w)].copy(); R.run(coef, c0, x, H.seeds(n, 100 + sweeps), burn=sweeps, ns=0, eloc=False, every=1000); ix = np.array([at[q.tobytes()] for q in x]); cnt = np.bincount(ix, minlength=len(conf)); bg = w * n > 10; check(f"stays exact after {sweeps} sweeps, chi2/dof over {bg.sum()} states", ((cnt - w * n) ** 2 / (w * n))[bg].mean(), 1.35)
print("ALL OK" if ok else "FAILED"); sys.exit(not ok)
