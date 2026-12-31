"""A short-ranged one-body Hamiltonian with a short-ranged singlet pairing field whose ground state is the pair function of a trained paired state, so that the state can be put on a longer cell.
pairmf.py in.npz out.npz lx ly nel"""
import sys, numpy as np, cbf, ppf, pairfit, meanfield as mf, hubbf as H
from scipy.optimize import minimize
def number(F, f): e = f * np.linalg.eigvalsh(1j * F); return (e * e / (1 + e * e)).sum()
def scaled(F, N):
    lo, hi = -40.0, 40.0
    for _ in range(80): m = (lo + hi) / 2; lo, hi = (m, hi) if number(F, np.exp(m)) < N else (lo, m)
    return F * np.exp((lo + hi) / 2)
def matrices(g):
    lab, sg, keys = mf.basis(g); Ss, sk = pairfit.shapes(g); return lab, sg, keys, np.array(Ss), sk
def assemble(h, S): L = len(S); Z = np.zeros((L, L)); D = np.block([[Z, S], [-S, Z]]); return np.block([[h, D], [-D, -h]])
def fit(st, iters=250):
    g = st.geo; L = g.L; M = 2 * L; lab, sg, keys, Ss, sk = matrices(g); use = np.array(sorted(keys)); pos = np.full(lab.max() + 1, -1); pos[use] = np.arange(len(use)); P = np.where(lab >= 0, pos[lab], -1); mask = P >= 0; nh = len(use); F = scaled(st.F, st.N)
    T = np.linalg.qr(np.vstack([F, np.eye(M)]))[0]                       # negative-energy space of the target
    def build(x): h = np.where(mask, x[:nh][P] * sg, 0.0); return (h + h.T) / 2, np.tensordot(x[nh:], Ss, 1)
    def f(x):
        e, v = np.linalg.eigh(assemble(*build(x))); o, u = v[:, :M], v[:, M:]; A = T.T @ o; ld = np.linalg.slogdet(A)[1]; K = np.linalg.solve(A, T.T @ u) / np.minimum(e[:M, None] - e[None, M:], -1e-9); G = -2 * u @ K.T @ o.T; G = (G + G.T) / 2; H = G[:M, :M] - G[M:, M:]; D = 2 * (G[:L, M + L:] - G[L:M, M:M + L])
        return -2 * ld, np.concatenate([np.bincount(P[mask], (H * sg)[mask], nh), np.einsum("aij,ij->a", Ss, D)])
    w, v = np.linalg.eigh(F @ F.T); top = v[:, -st.N:]; par0 = mf.fit(cbf.State(g, st.N, top, st.b.b, prof=st.b.prof), 150); H0 = ppf.hamiltonian(par0, g); e = np.linalg.eigvalsh(H0); H0 = H0 - (e[st.N - 1] + e[st.N]) / 2 * np.eye(M)      # start from the unpaired fit of the dominant pairs
    x0 = np.concatenate([np.bincount(P[mask], (H0 * sg)[mask], nh) / np.bincount(P[mask], minlength=nh), [np.sum(S * ppf.dwave(g)) / S.sum() * .05 for S in Ss]]); it = [0]
    def show(x):
        it[0] += 1
        if it[0] % 50 == 0: print("   step", it[0], round(f(x)[0], 4), flush=True)
    r = minimize(f, x0, jac=True, method="L-BFGS-B", callback=show, options=dict(maxiter=iters, maxfun=2 * iters)); h, S = build(r.x)
    print("parameters", len(x0), "-log overlap^2: start", round(f(x0)[0], 3), "fitted", round(r.fun, 4), "steps", r.nit); return {keys[k][0]: r.x[pos[k]] * keys[k][1] for k in use}, dict(zip(sk, r.x[nh:])), f, x0
def pairs(par, field, G, N):
    h = ppf.hamiltonian(par, G); Ss, sk = pairfit.shapes(G); S = sum(field[k] * s for k, s in zip(sk, Ss)); F, inf = ppf.pairfunction(h, S, N); return F, inf, S
if __name__ == "__main__":
    st, d = ppf.load(sys.argv[1]); lx, ly, N = map(int, sys.argv[3:6]); par, field, f, x0 = fit(st)
    big = sorted(field.items(), key=lambda q: -abs(q[1]))[:12]; print("largest pair fields (|dx|, ((row, dy), (row, dy))):", [(k, round(v, 4)) for k, v in big])
    G = cbf.Geo(lx, ly, st.geo.lam, 0, st.geo.rb); F, inf, S = pairs(par, field, G, N); print({k: round(float(v), 4) for k, v in inf.items()}); y = G.lat.y; np.savez(sys.argv[2][:-4] + "_field.npz", keys=np.array([str(k) for k in field]), field=np.array(list(field.values())), hkeys=np.array([str(k) for k in par]), h=np.array(list(par.values()))); b, k = mf.tables(st.b, G); q = np.linalg.eigh(F @ F.T)[1][:, -N:]
    if lx % st.geo.lx == 0 and ly % st.geo.ly == 0 and N * st.geo.L == st.N * G.L: x = np.tile(d["x"].reshape(len(d["x"]), st.geo.lx, st.geo.ly), (1, lx // st.geo.lx, ly // st.geo.ly)).reshape(-1, G.L).astype(np.int8)
    else: x = H.random_conf(G.lat, 256, N // 2, N // 2, 11); print("random walkers: warm up for longer")
    ppf.State(cbf.State(G, N, q, b, U=st.U, t2=st.b.t2, **k, **{z: getattr(st.b, z) for z in ("f0", "fm", "hop", "kap", "ja")}), F).save(sys.argv[2], x=x, it=0)
