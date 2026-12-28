"""Compute exact 1-step Lanczos energy E_1 = min_alpha <Psi|(1+a H) H (1+a H)|Psi> / <Psi|(1+a H)^2|Psi>
directly from the saved Marshall+Jastrow+Complex-RBM checkpoints on J2=0.7 and J2=0.8!
Uses exact H|Psi> evaluated via libstriped_marshall_rbm.so on 256 independent equilibrated samples."""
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

for j2, listed in [(0.7, -0.522091), (0.8, -0.577310)]:
    t0 = time.time()
    z = np.load(os.path.join(here, f"ckpts/marshall_rbm4_{j2:g}.npz"))
    params = np.ascontiguousarray(z["params"], dtype=np.float64)
    n_rbm = int(z["n_rbm"])
    X = np.ascontiguousarray(z["X_state"].copy(), dtype=np.int8)
    # Generate 256 equilibrated configs (16 chains x 16 draws separated by 5 sweeps)
    acc = ctypes.c_double(0.0)
    Ee = np.empty(len(X))
    confs = []
    for k in range(16):
        lib.marshall_sample(j2, n_rbm, params, len(X), 5, 1, 1, 8800 + k, X, Ee, None, None, None, ctypes.byref(acc))
        confs.append(X.copy())
    Xc = np.ascontiguousarray(np.concatenate(confs, axis=0))  # (256, 64)
    M = len(Xc)
    lpr0, lpi0, elr0, eli0 = [np.empty(M) for _ in range(4)]
    lib.marshall_probe(j2, n_rbm, params, M, Xc, lpr0, lpi0, elr0, eli0)
    El0 = elr0 + 1j * eli0
    # Compute H^2 local energy E2_loc(x) = sum_{x'} H_{xx'} (psi(x')/psi(x)) E_L(x')
    # and H^3 expectation <H^3> = Re(<E_L^* E2_loc>)!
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

    # Moments: H1 = <H>, H2 = <H^2>, H3 = <H^3>
    # Exact 2x2 Lanczos in basis {|Psi>, (H - H1)|Psi>}:
    H1 = float(np.mean(El0.real))
    H2 = float(np.mean(np.abs(El0)**2))
    H3 = float(np.mean((El0.conj() * E2_loc).real))
    var = H2 - H1**2
    skew = H3 - 3*H1*H2 + 2*H1**3
    # 2x2 generalized eigenvalue problem:
    # S = [[1, 0], [0, var]], Hmat = [[H1, var], [var, H3 - 2*H1*H2 + H1**3]]
    d2 = H3 - 2*H1*H2 + H1**3 - H1*var  # = skew
    # E_1 = H1 + (skew - sqrt(skew^2 + 4*var^3)) / (2*var)
    E1 = H1 + (skew - np.sqrt(skew**2 + 4.0 * var**3)) / (2.0 * var)
    alpha = (E1 - H1) / var
    print(f"J2={j2}: H1/N={H1/N:.6f} | var/N={var/N:.5f} | 1-step Lanczos E1/N={E1/N:.6f} (drop={(E1-H1)/N:+.6f}) | alpha={alpha:.4f} | listed={listed:.6f} | gap={(E1/N-listed):+.6f} | dt={time.time()-t0:.1f}s", flush=True)
