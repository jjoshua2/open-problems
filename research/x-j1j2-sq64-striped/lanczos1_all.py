"""Exact 1-step Lanczos moments (M=1024, 16-chain jackknife) on all 5 striped 8x8 J1-J2 rows."""
import os, sys, time, ctypes, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
lib = ctypes.CDLL(os.path.join(here, "libstriped_marshall_rbm.so"))
lib.marshall_probe.argtypes = [
    ctypes.c_double, ctypes.c_int,
    np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
    ctypes.c_int,
    np.ctypeslib.ndpointer(np.int8, flags="C_CONTIGUOUS"),
    np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
    np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
    np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
    np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
]
lib.marshall_sample.argtypes = [
    ctypes.c_double, ctypes.c_int,
    np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
    ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
    np.ctypeslib.ndpointer(np.int8, flags="C_CONTIGUOUS"),
    np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
    ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
    ctypes.POINTER(ctypes.c_double),
]

N = 64; L = 8
TARGETS = [
    ("J1J2/square_64_P_0.65", 0.65, -0.498312),
    ("J1J2/square_64_P_0.7",  0.70, -0.522091),
    ("J1J2/square_64_P_0.8",  0.80, -0.577310),
    ("J1J2/square_64_P_0.9",  0.90, -0.637518),
    ("J1J2/square_64_P_1",    1.00, -0.700508),
]

def make_bonds(j2):
    ix = lambda x, y: (x % L) * L + (y % L)
    b = []
    for x in range(L):
        for y in range(L):
            i = ix(x, y)
            b.append((i, ix(x+1, y), 1.0)); b.append((i, ix(x, y+1), 1.0))
    for x in range(L):
        for y in range(L):
            i = ix(x, y)
            b.append((i, ix(x+1, y+1), j2)); b.append((i, ix(x+1, y-1), j2))
    return b

def lanczos1_from_arrays(El0, E2_loc):
    # Use <H> = Re<El0>, <H^2> = <|El0|^2>, <H^3> = Re<El0^* E2_loc>
    # Also evaluate E(alpha) = (H1 + 2*a*H2 + a^2*H3) / (1 + 2*a*H1 + a^2*H2) with centered u = El0 - H1:
    # S = [[1, 0], [0, var]], Hmat = [[H1, var], [var, <u^* (E2_loc - H1*El0)>]]
    H1 = float(np.mean(El0.real))
    u = El0 - H1
    var = float(np.mean(np.abs(u)**2))
    # <Psi|(H-H1) H (H-H1)|Psi> = <(H-H1)^3> + H1 * <(H-H1)^2>
    # Note: (H - H1)^2 |Psi> has local value (E2_loc - 2*H1*El0 + H1^2)
    h11 = float(np.mean((u.conj() * (E2_loc - H1 * El0)).real))
    skew = h11 - H1 * var
    E1 = H1 + (skew - np.sqrt(skew**2 + 4.0 * var**3)) / (2.0 * var)
    alpha = (E1 - H1) / var
    return H1, var, E1, alpha

for iid, j2, listed in TARGETS:
    t0 = time.time()
    z = np.load(os.path.join(here, f"ckpts/marshall_rbm4_{j2:g}.npz"))
    params = np.ascontiguousarray(z["params"], dtype=np.float64)
    n_rbm = int(z["n_rbm"])
    X = np.ascontiguousarray(z["X_state"].copy(), dtype=np.int8)
    C = len(X)
    acc = ctypes.c_double(0.0)
    Ee = np.empty(C)
    confs = []
    for k in range(64):  # 16 * 64 = 1024 samples
        lib.marshall_sample(j2, n_rbm, params, C, 4, 1, 1, 9900 + k, X, Ee, None, None, None, ctypes.byref(acc))
        confs.append(X.copy())
    Xc = np.ascontiguousarray(np.concatenate(confs, axis=0))  # (1024, 64)
    ch_id = np.tile(np.arange(C), 64)
    M = len(Xc)
    lpr0, lpi0, elr0, eli0 = [np.empty(M) for _ in range(4)]
    lib.marshall_probe(j2, n_rbm, params, M, Xc, lpr0, lpi0, elr0, eli0)
    El0 = elr0 + 1j * eli0
    bonds = make_bonds(j2)
    E2_loc = np.empty(M, dtype=np.complex128)
    for k in range(M):
        x = Xc[k]
        diag = 0.0; flips = []; fJ = []
        for i, j, Jij in bonds:
            if x[i] == x[j]: diag += 0.25 * Jij
            else:
                diag -= 0.25 * Jij
                xf = x.copy(); xf[i], xf[j] = xf[j], xf[i]
                flips.append(xf); fJ.append(0.5 * Jij)
        Xf = np.ascontiguousarray(np.stack(flips), dtype=np.int8)
        nf = len(Xf)
        lprf, lpif, elrf, elif_ = [np.empty(nf) for _ in range(4)]
        lib.marshall_probe(j2, n_rbm, params, nf, Xf, lprf, lpif, elrf, elif_)
        ratios = np.exp((lprf - lpr0[k]) + 1j * (lpif - lpi0[k]))
        E2_loc[k] = diag * El0[k] + np.sum(np.asarray(fJ) * ratios * (elrf + 1j * elif_))

    H1, var, E1, alpha = lanczos1_from_arrays(El0, E2_loc)
    # 16-chain jackknife for E1/N
    jk = []
    for c_drop in range(C):
        mask = ch_id != c_drop
        _, _, e1_j, _ = lanczos1_from_arrays(El0[mask], E2_loc[mask])
        jk.append(e1_j / N)
    jk = np.array(jk)
    e1_se = float(np.sqrt((C - 1) / C * np.sum((jk - jk.mean())**2)))
    print(f"{iid:22s} | H1/N={H1/N:.6f} | E1/N={E1/N:.6f}({e1_se:.6f}) | alpha={alpha:+.4f} | listed={listed:.6f} | gap={E1/N-listed:+.6f} ({(E1/N-listed)/e1_se:+.1f} SE) | dt={time.time()-t0:.1f}s", flush=True)
