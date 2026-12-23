"""Energy gain of psi' = psi (1 + sum_g c_g F_g), F_g fitted combinations of two-spin bond terms, from samples of psi (correlated, no new sampling). usage: state n_fit n_energy"""
import sys, time, numpy as np, scipy.linalg as sl, hubbf as H, pbf, multiprocessing as mp
st, d = pbf.load(sys.argv[1]); nf, ne = int(sys.argv[2]), int(sys.argv[3]); g = st.geo; L = g.L; nn = g.nn; AR = np.arange(L)[:, None]; I_ = np.arange(L); nc = 64
x = d["x"][np.arange(nc) % len(d["x"])].copy(); r = H.seeds(nc, 21); st.run(x, r, seeded=False, burn=20, single=True, eloc=False); oc, oe, ol, _ = st.run(x, r, ns=(nf + ne) // nc + 1, thin=4); conf = oc.reshape(-1, L).copy(); e = oe.reshape(-1); H.lib.set_threads(1)
ydir = np.array([0 if abs(int(g.nn[L // 2, q]) - L // 2) in (1, g.ly - 1) else 1 for q in range(4)])
def feats(c):
    GG = []; T = []
    for t in (0, 1):
        D = np.exp([st.h0[t, a, c[a]] + st.h[t, a, np.arange(g.K), c[a], c[g.nb[a]]].sum() for a in range(L)]) if False else np.exp(st.h0[t, I_, c] + st.h[t, AR, np.arange(g.K)[None], c[:, None], c[g.nb]].sum(1)); W = np.zeros((L, L)); W[AR, g.nbB] = st.B[t][AR, np.arange(g.KB)[None], ((c == 3) * 1)[:, None], c[g.nbB]]; W *= D; occ = np.where(c >> t & 1)[0]; w = W[occ]; GG.append(w.T @ np.linalg.solve((w @ st.Phi[t]).T, st.Phi[t].T))
    o = np.zeros((4, 4, 4)); hp = np.zeros((2, 2, 4, 4)); fl = np.array([0, 2, 1, 3])
    for q in range(4): j = nn[:, q]; np.add.at(o[ydir[q]], (c, c[j]), GG[0][I_, j] * GG[1][j, I_]); np.add.at(o[2 + ydir[q]], (c, c[j]), GG[0][I_, j] * GG[1][I_, j]); np.add.at(hp[0][ydir[q]], (c, c[j]), GG[0][I_, j]); np.add.at(hp[0][ydir[q]], (fl[c], fl[c[j]]), GG[1][I_, j])
    return np.concatenate([o.ravel(), hp[0].ravel()])
def conn(c):
    out = []
    for i in range(L):
        for q in range(4):
            j = nn[i, q]
            for b in (1, 2):
                if c[i] & b and not c[j] & b: y = c.copy(); y[i] ^= b; y[j] ^= b; out.append(y)
    return np.array(out, np.int8)
with mp.get_context("fork").Pool(int(sys.argv[4]) if len(sys.argv) > 4 else 1) as pool:
    F = np.array(pool.map(feats, conf[:nf], chunksize=32)); y = e[:nf]; med = np.median(y); s = 1.4826 * np.median(abs(y - med)); y = np.clip(y, med - 6 * s, med + 6 * s); mu = F.mean(0); C = F - mu; sd = C.std(0) + 1e-9; C /= sd; w = -sl.solve(C.T @ C / nf + 0.02 * np.eye(C.shape[1]), C.T @ (y - y.mean()) / nf, assume_a="pos"); grp = [slice(0, 32), slice(32, 64), slice(64, 96)]; print("fit R2 (in sample)", 1 - ((y - y.mean() + C @ w) ** 2).mean() / y.var())
comb = lambda f: np.array([(((f - mu) / sd)[q] @ w[q]) for q in grp])
def one(k):
    c = conf[nf + k]; f0 = comb(feats(c)); Y = conn(c); lr = st.evaluate(np.concatenate([c[None], Y]), eloc=False); ra = lr[2][1:] * lr[2][0] * np.exp(lr[1][1:] - lr[1][0]); sg = np.ones(len(Y))
    for z, yy in enumerate(Y):
        i, j = np.where(yy != c)[0]; b = (yy[i] ^ c[i]); t = 0 if b == 1 else 1; sg[z] = -1 if ((c[i + 1:j] >> t) & 1).sum() % 2 else 1
    t_ = -ra * sg; hf = sum(a * comb(feats(yy)) for a, yy in zip(t_, Y)); return np.concatenate([f0, hf + 8.0 * (c == 3).sum() * f0, [t_.sum() + 8.0 * (c == 3).sum()]])
with mp.get_context("fork").Pool(int(sys.argv[4]) if len(sys.argv) > 4 else 1) as pool: t0 = time.time(); R = np.array(pool.map(one, range(ne), chunksize=4)); print("time", time.time() - t0, "check eloc", np.abs(R[:, 6] - e[nf:nf + ne]).max())
f = np.c_[np.ones(ne), R[:, :3]]; h = np.c_[R[:, 6], R[:, 3:6]]
def solve(idx, sel):
    S = f[sel][:, idx].T @ f[sel][:, idx] / len(sel); K = f[sel][:, idx].T @ h[sel][:, idx] / len(sel); K = .5 * (K + K.T) if False else K; w_, v = sl.eig(K, S); w_ = w_.real; k = np.argmin(np.where(np.abs(v[0]) > .3 * np.abs(v).max(0), w_, 9e9)); return w_[k], (v[:, k] / v[0, k]).real
rng = np.random.default_rng(0)
for name, idx in dict(exchange=[0, 1], pair=[0, 2], hop=[0, 3], both=[0, 1, 2], all=[0, 1, 2, 3]).items():
    E, v = solve(idx, np.arange(ne)); b = [solve(idx, rng.integers(ne, size=ne))[0] - h[q := rng.integers(1), 0] * 0 for _ in range(40)]; base = h[:, 0].mean(); boot = []
    for _ in range(60): q = rng.integers(ne, size=ne); boot.append(solve(idx, q)[0] - h[q, 0].mean())
    print(f"{name:9s} gain per site {(E - base) / L:+.5f} +- {np.std(boot) / L:.5f}  coefficients {np.round(v[1:], 3)}")
