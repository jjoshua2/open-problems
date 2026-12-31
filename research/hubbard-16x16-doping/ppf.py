"""Paired version of a cbf state (ppf.cpp): the determinant becomes a Pfaffian with the pair function F of a one-body Hamiltonian plus a singlet pairing field on the bonds."""
import ctypes, os, numpy as np, hubbf as H, cbf, tbf, meanfield as mf
lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libppf.so")); P = H.P; C, D = ctypes.c_int, ctypes.c_double
def hamiltonian(par, g):
    """one-body matrix from meanfield.fit's parameters, on the same width"""
    lab, sg, keys = mf.basis(g); x = np.zeros(lab.max() + 2)
    for k, (key, s) in keys.items(): x[k] = par[key] * s
    h = np.where(lab >= 0, x[lab] * sg, 0.0); return (h + h.T) / 2
def signed(M, g):
    """a matrix over sites or spin orbitals, given by displacements, on a cell with antiperiodic edges (cbf.edges); entries half a cell apart along such an edge are dropped"""
    return M * np.tile(np.where(g.half, 0, g.wrap), (len(M) // g.L,) * 2) if hasattr(g, "wrap") else M
def dwave(g, row=None):
    """d-wave singlet field on nearest-neighbour bonds, +1 along x and -1 along y; row(y) an optional weight, averaged over the two ends"""
    L = g.L; l = g.lat; S = np.zeros((L, L)); w = np.ones(L) if row is None else row(l.y)
    for i in range(L):
        for d, j in enumerate(g.nn[i]): S[i, j] = (1 if d > 1 else -1) * (w[i] + w[j]) / 2
    return S
def swave(g): return np.abs(dwave(g))
def pairfunction(h, S, N):
    """F of the paired ground state of c+ h c + (1/2 c+ D c+^T + h.c.), D = [[0, S], [-S, 0]], mean number N"""
    M = len(h); L = M // 2; Dl = np.block([[np.zeros((L, L)), S], [-S, np.zeros((L, L))]]); lo, hi = np.linalg.eigvalsh(h)[[0, -1]]
    for _ in range(60):
        mu = (lo + hi) / 2; A = h - mu * np.eye(M); e, v = np.linalg.eigh(np.block([[A, Dl], [-Dl, -A]])); v = v[:, M:]; n = (v[M:] ** 2).sum()
        if n < N: lo = mu
        else: hi = mu
    u, w = v[:M], v[M:]; F = -np.linalg.solve(u.T, w.T); F = (F - F.T) / 2; return F / np.abs(F).max(), dict(mu=mu, number=n, gap=2 * e[M])
def slater(Phi):
    """F of a determinant: any pairing of the orbitals gives the same state"""
    J = np.kron(np.eye(Phi.shape[1] // 2), [[0, 1.], [-1, 0]]); return Phi @ J @ Phi.T
class State:
    def __init__(s, base, F): s.b, s.F, s.geo, s.N, s.U = base, np.ascontiguousarray(F, np.float64), base.geo, base.N, base.U
    def run(s, conf, rng, burn=0, ns=1, thin=1, pswap=0.35, pany=0.05, every=4, eloc=True, single=True):
        nc, L = conf.shape; oc = np.empty((ns, nc, L), np.int8); oe = np.full((ns, nc), np.nan); ol = oe.copy(); info = np.zeros(3); p = s.b.pars()
        lib.prun2(C(int(single)), ctypes.byref(p), P(s.F), C(nc), P(conf), P(rng), C(burn), C(ns), C(thin), D(pswap), D(pany), C(every), P(oc), P(oe if eloc else None), P(ol), P(info)); return oc, oe, ol, info
    def evaluate(s, conf, dF=None, eloc=True):
        conf = np.ascontiguousarray(conf, np.int8); n = len(conf); e = np.zeros(n) if eloc else None; l = np.zeros(n); sg = np.zeros(n, np.int32); nF = 0 if dF is None else len(dF); O = np.zeros((n, nF)) if nF else None; d = np.ascontiguousarray(dF, np.float64) if nF else None; p = s.b.pars()
        bad = lib.peval2(ctypes.byref(p), P(s.F), C(n), P(conf), P(e), P(l), P(sg), C(nF), P(d), P(O)); return e, l, sg, O, bad
    def derivatives(s, conf, cls, dF):
        """log|psi|, O[n][classes of cbf + pair directions]; the orbital classes act as F <- (1 + X) F (1 + X)^T"""
        conf = np.ascontiguousarray(conf, np.int8); n = len(conf); l = np.zeros(n); sg = np.zeros(n, np.int32); nP = cls["n"]; d = np.ascontiguousarray(dF, np.float64); O = np.empty((n, nP + len(d)), np.float32); p = s.b.pars()
        bad = lib.peval3(ctypes.byref(p), P(s.F), C(n), P(conf), P(l), P(sg), C(nP), *[P(cls[k]) for k in ("b", "f0", "fm", "hop", "kap", "ja", "O", "gO", "J")], C(len(d)), P(d), P(O)); return l, O, bad
    def updated(s, cls, step, dF):
        n = cls["n"]; b = s.b.updated(cls, step[:n], ortho=False); x = np.append(step[:n], 0.0); X = np.eye(len(s.F)) + x[cls["O"]] * cls["gO"]; F = X @ (s.F + np.tensordot(step[n:], dF, 1)) @ X.T; F = (F - F.T) / 2; return State(b, F)
    def save(s, path, **extra): s.b.save(path, F=s.F, **extra)
def load(path): b, d = cbf.load(path); return State(b, d["F"]), d
