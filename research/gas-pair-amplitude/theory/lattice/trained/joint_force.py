"""trained 4x4 state and its two-body response trained together, on exact draws: joint.py U steps [directions] [name]"""
import sys, time, numpy as np, scipy.linalg as sl
U = float(sys.argv[1]); steps = int(sys.argv[2]); nd = int(sys.argv[3]) if len(sys.argv) > 3 else 120; name = sys.argv[4] if len(sys.argv) > 4 else 'jt'
sys.path.insert(1, '/home/user/rt2'); sys.path.append('/home/user/open-problems/research/gas-pair-amplitude/theory/lattice'); sys.argv = [sys.argv[0], '%g' % U, '0']
import os, fit, lfit, ppf, prf, cbf, ed
from train_exact import X as CONF
fit.L = 16; g = cbf.Geo(4, 4, 4, 0, 3); cls = cbf.classes(g, freeze=("fm", "O")); P = cls["n"]; E0 = {2: -21.376951, 4: -19.580938, 8: -17.510367}[int(U)]; lab = None
def feats(st, conf):
    global lab, n
    R = prf.Resp(ppf.State(st, ppf.slater(st.Phi))); f = R.feat(conf, h=False)[0]
    if lab is None: m = f.shape[1] // R.ncl // 128; lab, n = lfit.groups(1, R.ncl, ch=lfit.NM); lab = lab.reshape(R.ncl, 6, 128)[:, :m].ravel()
    return fit.reduce(f, lab, n)
def psi0(st, conf):
    _, l, s, _, _ = st.evaluate(conf, eloc=False); l[~np.isfinite(l)] = -1e9; return l, s
def table(st):                                                       # psi0 and all response vectors on every configuration
    l, s = psi0(st, CONF); M = s * np.exp(l - l.max()); nm = np.linalg.norm(M); M /= nm; A = None
    for a in range(0, len(CONF), 40000):
        f = feats(st, CONF[a:a + 40000]); f[(abs(M[a:a + 40000]) < 1e-9) | ~np.isfinite(f).all(1)] = 0
        if A is None: A = np.empty((n + 1, len(CONF)), np.float32)
        A[1:, a:a + 40000] = (f * M[a:a + 40000, None]).T
    A[0] = M; return A
def best(A):                                                         # exact best coefficients
    keep = np.where((A.astype(np.float32) ** 2).sum(1) > 1e-10)[0]; V = A[keep]; HV = np.empty_like(V); sh = (ed.C, ed.nr)
    for a in range(len(V)): HV[a] = ed.H(V[a].reshape(sh).astype(float), U).ravel()
    S = (V @ V.T).astype(float); h = (HV @ V.T).astype(float); h = (h + h.T) / 2; d = np.sqrt(np.diag(S)); S /= np.outer(d, d); h /= np.outer(d, d); w, z = np.linalg.eigh(S); k = w > 2e-5; x = z[:, k] / np.sqrt(w[k]); ev, y = np.linalg.eigh(x.T @ h @ x); c = np.zeros(len(A)); c[keep] = (x @ y[:, 0]) / d; return ev[0], c
en = lambda M: float((M * ed.H(M, U)).sum() / (M * M).sum()); full = lambda A, c: np.tensordot(c, A, 1).reshape(ed.C, ed.nr).astype(float)
st = cbf.load(name + '_%g.npz' % U)[0] if os.path.exists(name + '_%g.npz' % U) else cbf.load('tr_%g.npz' % U)[0]; rng = np.random.default_rng(3); t = time.time(); A = table(st); E, c = best(A); M = full(A, c); e0 = en(A[0].reshape(ed.C, ed.nr).astype(float)); E = en(M); print('state alone misses %.6f, with response %.6f  (%.0f s)' % (e0 - E0, E - E0, time.time() - t), flush=True); del A
np.save('/tmp/M1.npy', M); M /= np.linalg.norm(M); el = (ed.H(M, U) / np.where(M == 0, 1, M)).ravel(); p = (M ** 2).ravel(); var = float(p @ (el - E) ** 2); ns = 32000; F = []; F0 = []; DD = 0; np.random.seed(0)
v = None; print('variance of the full state %.5f, Lanczos gain known: excitation scale = variance / gain' % var, flush=True)
for b in range(4):
    i = rng.choice(M.size, ns, p=p / p.sum()); x = CONF[i]; e = el[i] - E; q = np.percentile(abs(e), 99); w0 = 1.; e = np.clip(e, -4 * q, 4 * q); e -= e.mean()
    if v is None: _, l, s, O, _ = st.evaluate(x, cls, eloc=False); O = O.astype(float); O -= O.mean(0); S = O.T @ O / ns; dg = np.sqrt(S.diagonal() + 1e-12); w, v = np.linalg.eigh(S / np.outer(dg, dg)); v = v[:, ::-1][:, :nd] / dg[:, None]; w = w[::-1][:nd]; v /= np.sqrt(w); print('largest and smallest direction kept', w[0], w[-1])
    def lnpsi(s2): l2, _ = psi0(s2, x); return l2 + np.log(abs(c[0] + feats(s2, x) @ c[1:]) + 1e-300)
    D = np.empty((ns, nd)); eps = .02
    for k in range(nd): D[:, k] = (lnpsi(st.updated(cls, eps * v[:, k])) - lnpsi(st.updated(cls, -eps * v[:, k]))) / (2 * eps)
    lim = 12 * np.median(abs(D), 0) + 1e-9; D = np.clip(D, -lim, lim); D -= D.mean(0); F.append(D.T @ e / ns); DD = DD + D.T @ D / ns; S1 = DD / (b + 1); wi = np.linalg.pinv(S1 + 1e-3 * np.diag(S1.diagonal()))
    pr = [2 * 0 + F[a] @ wi @ F[z] for a in range(len(F)) for z in range(a)]; print('batch %d: f S^-1 f own %.5f, between batches' % (b, F[-1] @ wi @ F[-1]), np.round(pr, 6), 'share of the variance that parameter changes hold %.1f%%' % (100 * np.mean(pr) / var if pr else 0), '%.0f s' % (time.time() - t), flush=True)
