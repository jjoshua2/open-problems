"""1) Exact research-stable 2.6 parity check for striped_marshall_rbm.cpp.
2) Fast SR scout on J2=0.8 (listed -0.577310) and J2=1.0 (listed -0.700508)!"""
import os, sys, json, time, ctypes, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, "/workspace/hubbard/verifier-rs26"]
from qrec_verify import hamiltonians as HH

lib = ctypes.CDLL(os.path.join(here, "libstriped_marshall_rbm.so"))
lib.marshall_n_params.argtypes = [ctypes.c_int]
lib.marshall_n_params.restype = ctypes.c_int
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
    ctypes.c_void_p,
    ctypes.c_void_p,
    ctypes.c_void_p,
    ctypes.POINTER(ctypes.c_double),
]

N = 64; L = 8
with open("/workspace/hubbard/open-problems/targets/v1.json") as f:
    v1 = json.load(f)
v1_by_id = {x["instance_id"]: x for x in (v1 if isinstance(v1, list) else v1["instances"])}

def py_logpsi(params, n_rbm, x):
    map_d = {}; k = 0
    for dx in range(5):
        for dy in range(5):
            if dx == 0 and dy == 0: continue
            map_d[(dx, dy)] = k; k += 1
    pv = params[:k]
    V = np.zeros((N, N))
    for i in range(N):
        xi, yi = i // L, i % L
        for j in range(N):
            if i == j: continue
            xj, yj = j // L, j % L
            V[i, j] = pv[map_d[(min((xj-xi)%L, (xi-xj)%L), min((yj-yi)%L, (yi-yj)%L))]]
    odd_up = sum(1 for i in range(N) if x[i] > 0 and ((i // L) & 1))
    lp = 0.5 * float(x @ V @ x) + (1j * np.pi if (odd_up & 1) else 0.0)
    stride = 2 * (1 + N)
    for c in range(n_rbm):
        pc = params[k + c * stride : k + (c + 1) * stride]
        bc = pc[0] + 1j * pc[1]
        W = pc[2:2+N] + 1j * pc[2+N:2+2*N]
        for px in range(L // 2):
            for py in range(L):
                r = (2 * px) * L + py
                rx, ry = r // L, r % L
                t = bc
                for j in range(N):
                    t += W[((j//L - rx)%L)*L + ((j%L - ry)%L)] * x[j]
                lp += np.log(np.cosh(t))
    return lp

# 1) Parity check
n_rbm = 2
np_tot = lib.marshall_n_params(n_rbm)
rng = np.random.default_rng(7)
p_test = rng.normal(scale=0.05, size=np_tot)
X_test = np.zeros((4, N), dtype=np.int8)
for k in range(4):
    perm = rng.permutation(N); X_test[k, perm[:32]] = 1; X_test[k, perm[32:]] = -1
lpr, lpi, elr, eli = [np.zeros(4) for _ in range(4)]
lib.marshall_probe(0.8, n_rbm, p_test, 4, X_test, lpr, lpi, elr, eli)
sl = HH.spin_lattice(v1_by_id["J1J2/square_64_P_0.8"])
bonds = [(int(a), int(b), float(sl["J1"])) for a, b, *_ in sl["nn"]] + [(int(a), int(b), float(sl["J2"])) for a, b, *_ in sl["nnn"]]
max_dlp = 0.0; max_del = 0.0
for k in range(4):
    lp0 = py_logpsi(p_test, n_rbm, X_test[k])
    max_dlp = max(max_dlp, abs(np.exp(lp0) / np.exp(lpr[k] + 1j * lpi[k]) - 1.0))
    el_ref = 0.0 + 0.0j
    for i, j, Jij in bonds:
        if X_test[k, i] == X_test[k, j]: el_ref += 0.25 * Jij
        else:
            el_ref -= 0.25 * Jij
            xf = X_test[k].copy(); xf[i], xf[j] = xf[j], xf[i]
            el_ref += 0.5 * Jij * np.exp(py_logpsi(p_test, n_rbm, xf) - lp0)
    max_del = max(max_del, abs(el_ref - (elr[k] + 1j * eli[k])))
print(f"MARSHALL-RBM PARITY (J2=0.8, n_rbm={n_rbm}, np={np_tot}): max|dpsi/psi|={max_dlp:.3e}, max|dE_loc|={max_del:.3e}", flush=True)
assert max_dlp < 1e-12 and max_del < 1e-12

# 2) Complex SR solver: Re(S) dp = -lr * Re(f)
def complex_sr(O_re, O_im, E_re, E_im, lr, eps):
    # O = O_re + i O_im, E = E_re + i E_im
    # Force: f_k = Re(<O_k^* (E - <E>)>) = <dO_re * dE_re + dO_im * dE_im>
    # Metric: S_{kl} = Re(<dO_k^* dO_l>) = (dO_re^T dO_re + dO_im^T dO_im) / M
    M = len(E_re)
    dEr = E_re - E_re.mean(); dEi = E_im - E_im.mean()
    dOr = O_re - O_re.mean(0); dOi = O_im - O_im.mean(0)
    f = (dOr.T @ dEr + dOi.T @ dEi) / M
    S = (dOr.T @ dOr + dOi.T @ dOi) / M
    S[np.diag_indices_from(S)] += eps
    dp = -lr * np.linalg.solve(S, f)
    return dp

def scout(j2, listed, n_rbm=4, steps=200, S=2400, lr0=0.05, eps=2e-3, chains=16):
    np_tot = lib.marshall_n_params(n_rbm)
    rng = np.random.default_rng(11)
    params = np.zeros(np_tot, dtype=np.float64)
    params[24:] = rng.normal(scale=0.02, size=np_tot - 24)
    X_state = np.zeros((chains, N), dtype=np.int8)
    for ch in range(chains):
        # Start near stripe + noise
        for i in range(N): X_state[ch, i] = 1 if ((i // L) & 1) == 0 else -1
        for _ in range(8):
            a = rng.integers(0, N); b = rng.integers(0, N)
            if X_state[ch, a] != X_state[ch, b]: X_state[ch, a], X_state[ch, b] = X_state[ch, b], X_state[ch, a]
    T = S // chains
    Er = np.empty(chains * T); Ei = np.empty(chains * T)
    Or = np.empty((chains * T, np_tot)); Oi = np.empty((chains * T, np_tot))
    acc = ctypes.c_double(0.0)
    t0 = time.time(); hist = []
    print(f"\n=== MARSHALL+JASTROW+COMPLEX-RBM J2={j2} (listed {listed:.6f}) | n_rbm={n_rbm} np={np_tot} ===", flush=True)
    for it in range(steps):
        burn = 40 if it == 0 else 2
        lib.marshall_sample(j2, n_rbm, params, chains, burn, T, 2, 1000 + it, X_state, Er, Ei.ctypes.data, Or.ctypes.data, Oi.ctypes.data, ctypes.byref(acc))
        lr = lr0 * (0.2 + 0.8 * 0.5 * (1.0 + np.cos(np.pi * it / max(1, steps - 1))))
        dp = complex_sr(Or, Oi, Er, Ei, lr, eps)
        params += np.clip(dp, -0.08, 0.08)
        hist.append(float(Er.mean() / N))
        if (it + 1) % 40 == 0 or it == steps - 1:
            print(f"  step {it+1:3d}: E/N {np.mean(hist[-20:]):.6f}  var/N {Er.var()/N:.5f}  acc {acc.value:.3f}  {time.time()-t0:.1f}s", flush=True)
    # Quick eval
    C_ev = 32; T_ev = 200
    X_ev = np.concatenate([X_state] * 2)
    Ee = np.empty(C_ev * T_ev)
    lib.marshall_sample(j2, n_rbm, params, C_ev, 60, T_ev, 2, 7777, X_ev, Ee, None, None, None, ctypes.byref(acc))
    ec = Ee.reshape(C_ev, T_ev).mean(1) / N
    print(f"  EVAL J2={j2}: E/N = {ec.mean():.6f}({ec.std(ddof=1)/np.sqrt(C_ev):.6f}) vs listed {listed:.6f} | diff = {ec.mean()-listed:+.6f} | var/N {Ee.var()/N:.5f}", flush=True)

scout(0.8, -0.577310, n_rbm=4, steps=200)
scout(1.0, -0.700508, n_rbm=4, steps=200)
