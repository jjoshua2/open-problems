"""Trial states and an exact linear-method optimiser. Everything is a sum over the full symmetric basis, no sampling."""
import numpy as np, ctypes as ct, scipy.linalg as sl
from cell import Cell, lib, P, I
MIN = {}
def nbr(c, sh):
    key = {1: [(1, 0), (-1, 0), (0, 1), (0, -1)], 2: [(1, 1), (-1, -1), (-1, 1), (1, -1)], 4: [(2, 0), (-2, 0), (0, 2), (0, -2)]}[sh]
    return np.array([[c.ix(c.sites[i] + np.array(v)) for v in key] for i in range(c.L)], np.int32)
def pair(c):
    out, names = [c.p.sum(1)], ["g"]
    for r in c.shells:
        A = ((c.r2 == r) / 1.0); d = {"q": c.q @ A, "s": c.s @ A, "p": c.p @ A}
        for a, b in ("qq", "ss", "pp", "qp"): out.append(0.5 * (d[a] * getattr(c, b)).sum(1)); names.append(f"J{a}{b}{r}")
    return np.array(out).T, names
def dh(c, shells=(1, 2)):
    D = (c.q == 1); H = (c.q == -1); out, names = [], []
    for sh in shells:
        n = nbr(c, sh); nH = H[:, n].sum(2); nD = D[:, n].sum(2)
        for m in (1, 2, 3, 4): out += [(D & (nH == m)).sum(1), (H & (nD == m)).sum(1)]; names += [f"DH{sh}_{m}", f"HD{sh}_{m}"]
    return np.array(out, float).T, names
# channels of the four neighbours +a -a +b -b: E = signed direction (dipole), M = plain count, Q = axis difference
CH = {"E": [(1, -1, 0, 0), (0, 0, 1, -1)], "M": [(1, 1, 1, 1)], "Q": [(1, 1, -1, -1)]}
FAM = ["q:qq", "q:ss", "q:pp", "q:qp", "p:qq", "p:ss", "p:pp", "p:qp", "s:sq", "s:sp"]
FAMX = FAM + ["q:pq", "p:pq", "s:qs", "s:ps"]
def triple(c, ch, s1=1, s2=1, fam=None):
    """sum_i B_i V_i[A] . V_i[A'], V_i[A] = sum over the four neighbours of (channel sign) A_j."""
    fam = fam or (FAM if s1 == s2 else FAMX); n1, n2 = nbr(c, s1), nbr(c, s2); out = []
    rot = np.array([[1, 1], [1, -1]]) / 2 if (ch == "E" and s1 != s2) else None
    V = {}
    for A in "qsp":
        a = getattr(c, A)
        for k, n in (("1", n1), ("2", n2)): V[A + k] = [(a[:, n] @ np.array(x, float)) for x in CH[ch]]
        if rot is not None: x, y = V[A + "2"]; V[A + "2"] = [(x - y) / 2, (x + y) / 2]    # diagonals (1,1),(-1,1) turned onto x, y
    for f in fam: B, A, A2 = f[0], f[2], f[3]; out.append(sum((getattr(c, B) * u * v).sum(1) for u, v in zip(V[A + "1"], V[A2 + "2"])))
    return np.array(out).T, [f"{ch}{s1}{s2}{f}" for f in fam]
class Model:
    def __init__(s, c, feats, bf=(), useB=True):
        """feats: list of (matrix, names); bf: backflow shells"""
        s.c = c; L = c.L; X = np.hstack([f[0] for f in feats]); s.jn = sum([f[1] for f in feats], []); s.mu = (c.w[:, None] * X).sum(0) / c.w.sum(); s.X = X - s.mu
        # pairing function classes: orbits of the pair vector under the point group, A1 and B1
        s.cls = np.full((2, L, L), -1, np.int32); s.cs = np.zeros((2, L, L)); s.kind = []; s.fn = []; o = c.ix((0, 0)); rot = [m for m, _ in c.ops]; b1 = lambda k: (-1) ** k
        kinds = (0, 1) if useB else (0,)
        for kd in kinds:
            seen = {}
            for j in range(L):
                orb = {}; ok = True
                for k, m in enumerate(rot): x = c.ix(c.sites[j] @ m); sg = b1(k) if kd else 1; ok &= orb.setdefault(x, sg) == sg
                if not ok or min(orb) != j: continue
                n = len(s.kind); s.kind.append(kd); s.fn.append(f"f{'AB'[kd]}{tuple(int(v) for v in c.im[o][j][0])}")
                for x, sg in orb.items(): seen[x] = (n, sg / np.sqrt(len(orb)))
            for i in range(L):
                for j in range(L):
                    x = c.ix(c.sites[j] - c.sites[i])
                    if x in seen: s.cls[kd, i, j], s.cs[kd, i, j] = seen[x]
        s.kind = np.array(s.kind, np.int32); s.nf = len(s.kind); s.sB = (1.0 if c.irrep == "A1" else -1.0) if useB else 0.0
        s.bf = bf; ns = [nbr(c, b) for b in bf]; s.nnb = np.array([n.shape[1] for n in ns] or [0], np.int32); s.nb = np.concatenate([n.ravel() for n in ns]) if ns else np.zeros(1, np.int32); s.ne = 8 * len(bf)
        s.names = s.fn + [f"bf{b}_{'so'[0] if o == 0 else 'd'}{t}" for b in bf for o in (0, 1) for t in "0ud2"] + s.jn; s.n = len(s.names)
    def wf(s, th, deriv=False):
        c = s.c; f, e, j = th[:s.nf], th[s.nf:s.nf + s.ne], th[s.nf + s.ne:]; psi = np.zeros(c.R); dp = np.zeros((c.R, s.nf + s.ne)) if deriv else None; ee = np.ascontiguousarray(e) if s.ne else np.zeros(1); ff = np.ascontiguousarray(f)
        lib.trial(ct.c_int64(c.R), P(c.u), P(c.d), I(s.nf), P(ff), P(s.cls), P(s.cs), P(s.kind), ct.c_double(s.sB), I(len(s.bf)), P(s.nnb), P(s.nb), P(ee), P(psi), P(dp) if deriv else None)
        J = s.X @ j; g = np.exp(J - J.max()) * c.sw; psi *= g; z = np.linalg.norm(psi); psi /= z
        if not deriv: return psi
        return psi, np.hstack([dp * (g / z)[:, None], s.X * psi[:, None]])
    def energy(s, th): v = s.wf(th); return v @ s.c.mul(v)
    def step(s, th, stats=None):
        """one linear-method step with an exact line search over shifts; returns new parameters and energy"""
        v, T = s.wf(th, True); T -= np.outer(v, v @ T); nr = np.linalg.norm(T, axis=0); ok = nr > 1e-9; T = T[:, ok] / nr[ok]; Hv = s.c.mul(v); E = v @ Hv; HT = s.c.mul(T)
        S = T.T @ T; M = T.T @ HT; M = (M + M.T) / 2; g = T.T @ Hv; e, Q = np.linalg.eigh(S); k = e > 1e-9 * e[-1]; B = Q[:, k] / np.sqrt(e[k]); M = B.T @ M @ B; g = B.T @ g; n = len(g)
        s.gn = np.linalg.norm(g); best = (E, th, None)
        ie = 1 / e[k]
        for a in s.shifts:
            for ep in ((0.0, 1e-3, 3e-2) if s.gn > 1e-2 else (0.0,)):      # second part of the shift holds back badly conditioned parameter directions
                A = np.zeros((n + 1, n + 1)); A[0, 0] = E; A[0, 1:] = A[1:, 0] = g; A[1:, 1:] = M + a * (np.eye(n) + ep * np.diag(ie)); w, V = np.linalg.eigh(A); i = np.argmax(np.abs(V[0]) * (w < E + 1e-9)); x = B @ (V[1:, i] / V[0, i]); d = np.zeros(s.n); d[ok] = x / nr[ok]
                for q in ((1.0, 0.4) if ep == 0 else (1.0,)):
                    t = th + q * d; En = s.energy(t)
                    if np.isfinite(En) and En < best[0]: best = (En, t, a); s.ep = ep
        if best[2] is not None: i = best[2]; s.shifts = (i * 0.1, i, i * 10) if i > 1e-6 else (1e-7, 1e-6, 1e-4)
        else: s.shifts = tuple(10 * x for x in s.shifts)
        return best[1], best[0]
    def opt(s, th, tol=1e-6, maxit=60, log=None):
        s.shifts = (1e-3, 0.1, 3.0); E = s.energy(th); quiet = 0
        for it in range(maxit):
            th, En = s.step(th); th[:s.nf] /= np.linalg.norm(th[:s.nf]); 
            if log: log(it, En, s.gn, s.shifts)
            quiet = quiet + 1 if E - En < tol else 0; E = En
            if quiet >= 3 or (quiet and s.gn < 1e-4): break
        s.it = it + 1; return th, E
    def start(s, seed=0, ntry=60):
        """smeared Fermi sea plus a d-wave part of the pairing function; best of ntry random settings by energy"""
        c = s.c; L = c.L; rng = np.random.default_rng(seed); T = np.zeros((L, L)); n1 = nbr(c, 1)
        for d in n1.T: T[np.arange(L), d] -= 1
        e, Q = np.linalg.eigh(T); m_ = (np.sort(e)[c.N - 1] + np.sort(e)[min(c.N, L - 1)]) / 2; dx = np.zeros((L, L))
        for k, d in enumerate(n1.T): dx[np.arange(L), d] += 1 if k < 2 else -1
        best = (np.inf, None)
        for _ in range(ntry):
            occ = 1 / (np.exp(np.clip((e - m_ - rng.uniform(-.5, .5)) / rng.choice([.2, .4, .8, 1.5]), -40, 40)) + 1); w = occ / (1 - occ + 1e-3); th = np.zeros(s.n); cs = rng.choice([.1, .3, 1., 3.]) * np.median(w); W = np.exp(-(e - m_) ** 2 / 2 / rng.choice([.5, 1, 2]) ** 2)
            FA = (Q * w) @ Q.T; FB = (Q * W) @ Q.T @ dx @ (Q * W) @ Q.T * cs
            for k in range(s.nf): kd = s.kind[k]; mm = s.cls[kd] == k; th[k] = ((FB if kd else FA) * s.cs[kd])[mm].sum() / L
            th[:s.nf] /= np.linalg.norm(th[:s.nf]); th[s.nf + s.ne] = rng.uniform(-2, -.5); E = s.energy(th)
            if np.isfinite(E) and E < best[0]: best = (E, th)
        return best[1]
def carry(m0, t0, m1):
    d = dict(zip(m0.names, t0)); return np.array([d.get(n, 0.0) for n in m1.names])
