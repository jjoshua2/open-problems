"""Exact research-stable 2.6 parity check + ultra-fast Striped Marshall + Jastrow + Complex RBM SR
across all five untouched 8x8 striped J1-J2 rows: J2 = 0.65, 0.7, 0.8, 0.9, 1.0."""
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
TARGETS = [
    ("J1J2/square_64_P_0.65", 0.65, -0.498312),
    ("J1J2/square_64_P_0.7",  0.70, -0.522091),
    ("J1J2/square_64_P_0.8",  0.80, -0.577310),
    ("J1J2/square_64_P_0.9",  0.90, -0.637518),
    ("J1J2/square_64_P_1",    1.00, -0.700508),
]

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

def hill_index(x, frac=0.05):
    dev = np.sort(np.abs(x - np.median(x)))
    k = max(20, int(frac * len(dev)))
    thresh = dev[-k - 1]
    if thresh <= 0: return 99.0
    ratios = dev[-k:] / thresh
    ratios = ratios[ratios > 1.0]
    return float(1.0 / np.mean(np.log(ratios))) if len(ratios) >= 5 else 99.0

def complex_sr(O_re, O_im, E_re, E_im, lr, eps):
    M = len(E_re)
    dEr = E_re - E_re.mean(); dEi = E_im - E_im.mean()
    dOr = O_re - O_re.mean(0); dOi = O_im - O_im.mean(0)
    f = (dOr.T @ dEr + dOi.T @ dEi) / M
    S = (dOr.T @ dOr + dOi.T @ dOi) / M
    S[np.diag_indices_from(S)] += eps
    return -lr * np.linalg.solve(S, f)

# 1) Exact parity check on all 5 rows
n_rbm_p = 2
np_p = lib.marshall_n_params(n_rbm_p)
rng = np.random.default_rng(7)
p_test = rng.normal(scale=0.05, size=np_p)
X_test = np.zeros((4, N), dtype=np.int8)
for k in range(4):
    perm = rng.permutation(N); X_test[k, perm[:32]] = 1; X_test[k, perm[32:]] = -1

print("=== PARITY CHECK (fast precomputed cosh/sinh vs research-stable 2.6 spin_lattice) ===", flush=True)
for iid, j2, listed in TARGETS:
    lpr, lpi, elr, eli = [np.zeros(4) for _ in range(4)]
    lib.marshall_probe(j2, n_rbm_p, p_test, 4, X_test, lpr, lpi, elr, eli)
    sl = HH.spin_lattice(v1_by_id[iid])
    bonds = [(int(a), int(b), float(sl["J1"])) for a, b, *_ in sl["nn"]] + [(int(a), int(b), float(sl["J2"])) for a, b, *_ in sl["nnn"]]
    max_del = 0.0
    for k in range(4):
        lp0 = py_logpsi(p_test, n_rbm_p, X_test[k])
        el_ref = 0.0 + 0.0j
        for i, j, Jij in bonds:
            if X_test[k, i] == X_test[k, j]: el_ref += 0.25 * Jij
            else:
                el_ref -= 0.25 * Jij
                xf = X_test[k].copy(); xf[i], xf[j] = xf[j], xf[i]
                el_ref += 0.5 * Jij * np.exp(py_logpsi(p_test, n_rbm_p, xf) - lp0)
        max_del = max(max_del, abs(el_ref - (elr[k] + 1j * eli[k])))
    print(f"  {iid:22s} | bonds={len(bonds)} | max|dE_loc|={max_del:.3e}", flush=True)
    assert max_del < 1e-12

# 2) Train & 2-seed evaluate all 5 rows
os.makedirs(os.path.join(here, "ckpts"), exist_ok=True)
summary = []
n_rbm = 4
np_tot = lib.marshall_n_params(n_rbm)
steps = 220; chains = 16; T = 80  # S = 1280/step, thin = 1

for iid, j2, listed in TARGETS:
    t0 = time.time()
    rng = np.random.default_rng(int(round(j2 * 100)) + 13)
    params = np.zeros(np_tot, dtype=np.float64)
    params[24:] = rng.normal(scale=0.02, size=np_tot - 24)
    X_state = np.zeros((chains, N), dtype=np.int8)
    for ch in range(chains):
        for i in range(N): X_state[ch, i] = 1 if ((i // L) & 1) == 0 else -1
        for _ in range(8):
            a = rng.integers(0, N); b = rng.integers(0, N)
            if X_state[ch, a] != X_state[ch, b]: X_state[ch, a], X_state[ch, b] = X_state[ch, b], X_state[ch, a]
    Er = np.empty(chains * T); Ei = np.empty(chains * T)
    Or = np.empty((chains * T, np_tot)); Oi = np.empty((chains * T, np_tot))
    acc = ctypes.c_double(0.0)
    hist = []; tail = []
    print(f"\n=== {iid} (listed {listed:.6f}) | n_rbm={n_rbm} np={np_tot} ===", flush=True)
    for it in range(steps):
        burn = 30 if it == 0 else 1
        lib.marshall_sample(j2, n_rbm, params, chains, burn, T, 1, 5000 + it, X_state, Er, Ei.ctypes.data, Or.ctypes.data, Oi.ctypes.data, ctypes.byref(acc))
        lr = 0.06 * (0.15 + 0.85 * 0.5 * (1.0 + np.cos(np.pi * it / max(1, steps - 1))))
        eps = 3e-3 if it < 60 else 1e-3
        dp = complex_sr(Or, Oi, Er, Ei, lr, eps)
        params += np.clip(dp, -0.08, 0.08)
        hist.append(float(Er.mean() / N))
        if it >= int(steps * 0.8): tail.append(params.copy())
        if (it + 1) % 55 == 0 or it == steps - 1:
            print(f"  step {it+1:3d}: E/N {np.mean(hist[-20:]):.6f}  var/N {Er.var()/N:.5f}  acc {acc.value:.3f}  {time.time()-t0:.1f}s", flush=True)
    p_fin = np.mean(tail, axis=0)

    # Two independent direct-sampling seeds (32 chains x 400 samples = 12,800 samples/seed)
    C_ev = 32; T_ev = 400
    ev = []
    for ev_seed in (101, 202):
        rng_e = np.random.default_rng(ev_seed)
        X_ev = np.zeros((C_ev, N), dtype=np.int8)
        h = C_ev // 2
        X_ev[:h] = np.concatenate([X_state] * (h // len(X_state) + 1))[:h]
        for ch in range(h, C_ev):
            perm = rng_e.permutation(N); X_ev[ch, perm[:32]] = 1; X_ev[ch, perm[32:]] = -1
        Ee = np.empty(C_ev * T_ev)
        lib.marshall_sample(j2, n_rbm, p_fin, C_ev, 80, T_ev, 2, ev_seed * 7919, X_ev, Ee, None, None, None, ctypes.byref(acc))
        ec = Ee.reshape(C_ev, T_ev).mean(1) / N
        em = float(ec.mean()); ese = float(ec.std(ddof=1) / np.sqrt(C_ev))
        hi = hill_index(Ee / N)
        ev.append((em, ese, hi, acc.value, float(Ee.var() / N)))
        print(f"  EVAL seed {ev_seed}: E/N = {em:.6f}({ese:.6f}) | stored {ec[:h].mean():.6f} rand {ec[h:].mean():.6f} | var/N {Ee.var()/N:.5f} | Hill {hi:.2f}", flush=True)
    w1, w2 = 1.0 / ev[0][1]**2, 1.0 / ev[1][1]**2
    ep = (w1 * ev[0][0] + w2 * ev[1][0]) / (w1 + w2)
    esep = 1.0 / np.sqrt(w1 + w2)
    z = (ep - listed) / esep
    print(f"  POOLED {iid}: E/N = {ep:.6f}({esep:.6f}) vs listed {listed:.6f} | diff = {ep - listed:+.6f} ({z:+.2f} SE) | dt={time.time()-t0:.1f}s", flush=True)
    np.savez(os.path.join(here, f"ckpts/marshall_rbm4_{j2:g}.npz"), iid=iid, j2=j2, listed=listed, n_rbm=n_rbm, params=p_fin, X_state=X_state, hist=hist, eval=ev)
    summary.append((iid, listed, ep, esep, z, ev[0][2], ev[1][2]))

print("\n=== SUMMARY TABLE ===", flush=True)
for iid, listed, ep, esep, z, h1, h2 in summary:
    print(f"  {iid:22s} | listed {listed:.6f} | pooled {ep:.6f}({esep:.6f}) | diff {ep-listed:+.6f} ({z:+.2f} SE) | Hill {h1:.2f}/{h2:.2f}", flush=True)
