"""Verify exact local-energy parity of striped_rbm_pp.so against research-stable 2.6 spin_lattice + finite-diff logpsi,
then run SR optimization on J2=0.8 (listed -0.577310) to test RBM+Jastrow+PP!"""
import os, sys, json, time, ctypes, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, "/workspace/hubbard/verifier-rs26"]
from qrec_verify import hamiltonians as HH
import fit, opt

lib = ctypes.CDLL(os.path.join(here, "libstriped_rbm_pp.so"))
lib.rbmpp_n_params.argtypes = [ctypes.c_int]
lib.rbmpp_n_params.restype = ctypes.c_int
lib.rbmpp_probe.argtypes = [
    ctypes.c_double, ctypes.c_int,
    np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
    ctypes.c_int,
    np.ctypeslib.ndpointer(np.int8, flags="C_CONTIGUOUS"),
    np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
    np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
]
lib.rbmpp_sample.argtypes = [
    ctypes.c_double, ctypes.c_int,
    np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
    ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
    np.ctypeslib.ndpointer(np.int8, flags="C_CONTIGUOUS"),
    np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
    ctypes.c_void_p,
    ctypes.c_void_p,
    ctypes.POINTER(ctypes.c_double),
]

N = 64; L = 8
with open("/workspace/hubbard/open-problems/targets/v1.json") as f:
    v1 = json.load(f)
v1_by_id = {x["instance_id"]: x for x in (v1 if isinstance(v1, list) else v1["instances"])}

def py_logpsi_exact(params, n_rbm, x):
    """Independent pure-Python reference log|psi| + sign for parity check."""
    F = np.zeros((N, N))
    for i in range(N):
        xi, yi = i // L, i % L
        par = xi & 1
        for j in range(N):
            xj, yj = j // L, j % L
            d = ((xj - xi) % L) * L + ((yj - yi) % L)
            F[i, j] = params[par * 64 + d]
    # Jastrow
    map_d = {}
    k = 0
    for dx in range(5):
        for dy in range(5):
            if dx == 0 and dy == 0: continue
            map_d[(dx, dy)] = k; k += 1
    pv = params[128:128 + k]
    V = np.zeros((N, N))
    for i in range(N):
        xi, yi = i // L, i % L
        for j in range(N):
            if i == j: continue
            xj, yj = j // L, j % L
            adx = min((xj - xi) % L, (xi - xj) % L)
            ady = min((yj - yi) % L, (yi - yj) % L)
            V[i, j] = pv[map_d[(adx, ady)]]
    up = np.where(x > 0)[0]; dn = np.where(x < 0)[0]
    sgn, logabs = np.linalg.slogdet(F[np.ix_(up, dn)])
    if int(up.sum()) % 2 == 1: sgn = -sgn
    jast = 0.5 * float(x @ V @ x)
    rbm = 0.0
    pr = params[128 + k:]
    for c in range(n_rbm):
        bc = pr[c * (1 + N)]
        W = pr[c * (1 + N) + 1 : (c + 1) * (1 + N)]
        for px in range(L // 2):
            for py in range(L):
                r = (2 * px) * L + py
                rx, ry = r // L, r % L
                t = bc
                for j in range(N):
                    jx, jy = j // L, j % L
                    d = ((jx - rx) % L) * L + ((jy - ry) % L)
                    t += W[d] * x[j]
                rbm += np.log(np.cosh(t))
    return logabs + jast + rbm, sgn

# 1) Exact parity check vs research-stable 2.6 spin_lattice
n_rbm = 2
np_tot = lib.rbmpp_n_params(n_rbm)
rng = np.random.default_rng(42)
p_test = rng.normal(scale=0.05, size=np_tot)
# Put well-conditioned F
ep = (-1.0) ** (np.arange(N) // L)
f0 = fit.bcs2(L, L, 1, 1, d=1.0, nn=0.1) * (1.0 + 0.35 * (ep[:, None] - ep[None, :]))
f0 /= np.abs(f0).max()
for par in (0, 1):
    i = par * L
    for j in range(N):
        d = ((j // L - i // L) % L) * L + ((j % L - i % L) % L)
        p_test[par * 64 + d] = f0[i, j]

X_test = np.zeros((4, N), dtype=np.int8)
for k in range(4):
    perm = rng.permutation(N)
    X_test[k, perm[:32]] = 1
    X_test[k, perm[32:]] = -1

out_lp = np.zeros(4); out_el = np.zeros(4)
lib.rbmpp_probe(0.8, n_rbm, p_test, 4, X_test, out_lp, out_el)

sl = HH.spin_lattice(v1_by_id["J1J2/square_64_P_0.8"])
bonds_rs26 = [(int(a), int(b), float(sl["J1"])) for a, b, *_ in sl["nn"]] + [(int(a), int(b), float(sl["J2"])) for a, b, *_ in sl["nnn"]]
max_dlp = 0.0; max_del = 0.0
for k in range(4):
    lp0, sg0 = py_logpsi_exact(p_test, n_rbm, X_test[k])
    max_dlp = max(max_dlp, abs(lp0 - out_lp[k]))
    el_ref = 0.0
    for i, j, Jij in bonds_rs26:
        if X_test[k, i] == X_test[k, j]:
            el_ref += 0.25 * Jij
        else:
            el_ref -= 0.25 * Jij
            xf = X_test[k].copy(); xf[i], xf[j] = xf[j], xf[i]
            lpf, sgf = py_logpsi_exact(p_test, n_rbm, xf)
            el_ref += 0.5 * Jij * (sgf * sg0) * np.exp(lpf - lp0)
    max_del = max(max_del, abs(el_ref - out_el[k]))
print(f"PARITY CHECK (J2=0.8, n_rbm={n_rbm}, np={np_tot}): max|dlog|={max_dlp:.3e}, max|dE_loc|={max_del:.3e}", flush=True)
assert max_dlp < 1e-12 and max_del < 1e-11
