"""SR driver for striped RBM + Spin-Jastrow + Projected Pair (RBM+PP) on 8x8 periodic square J1-J2."""
import os, sys, time, ctypes, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here]
import fit, opt

lib = ctypes.CDLL(os.path.join(here, "libstriped_rbm_pp.so"))
lib.rbmpp_n_params.argtypes = [ctypes.c_int]
lib.rbmpp_n_params.restype = ctypes.c_int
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

def pack_f(f_mat):
    p = np.zeros(128, dtype=np.float64)
    for par in (0, 1):
        i = par * L
        for j in range(N):
            d = ((j // L - i // L) % L) * L + ((j % L - i % L) % L)
            p[par * 64 + d] = f_mat[i, j]
    m = np.abs(p).max()
    if m > 0: p /= m
    return p

def hill_index(x, frac=0.05):
    x = np.asarray(x, dtype=np.float64)
    dev = np.abs(x - np.median(x))
    dev = np.sort(dev)
    k = max(20, int(frac * len(dev)))
    top = dev[-k:]
    thresh = dev[-k - 1]
    if thresh <= 0: return 99.0
    ratios = top / thresh
    ratios = ratios[ratios > 1.0]
    if len(ratios) < 5: return 99.0
    return float(1.0 / np.mean(np.log(ratios)))

def train_and_eval(j2, listed, n_rbm=4, steps=160, S=2400, rate=0.04, eps=2e-3, chains=16, seed=1, init_host=None, out_path=None):
    np_tot = lib.rbmpp_n_params(n_rbm)
    rng = np.random.default_rng(seed)
    params = np.zeros(np_tot, dtype=np.float64)
    if init_host and os.path.exists(init_host):
        z = np.load(init_host)
        params[:128] = pack_f(z["f"])
        x0 = z["x"]
        X_state = np.ascontiguousarray(np.concatenate([x0] * (chains // len(x0) + 1))[:chains].astype(np.int8))
    else:
        ep = (-1.0) ** (np.arange(N) // L)
        f0 = fit.bcs2(L, L, 1, 1, d=1.0, nn=0.1) * (1.0 + 0.45 * (ep[:, None] - ep[None, :]))
        params[:128] = pack_f(f0)
        X_state = np.zeros((chains, N), dtype=np.int8)
        for ch in range(chains):
            perm = rng.permutation(N)
            X_state[ch, perm[:32]] = 1
            X_state[ch, perm[32:]] = -1
    # Small random init for RBM weights (breaks channel symmetry)
    n_jast = np_tot - 128 - n_rbm * (1 + N)
    params[128 + n_jast:] = rng.normal(scale=0.02, size=n_rbm * (1 + N))

    T = max(1, S // chains)
    E_buf = np.empty(chains * T, dtype=np.float64)
    O_buf = np.empty((chains * T, np_tot), dtype=np.float64)
    acc = ctypes.c_double(0.0)
    t0 = time.time()
    hist = []
    tail_p = []

    print(f"=== J2={j2} (listed {listed:.6f}) | n_rbm={n_rbm} | np={np_tot} | steps={steps} S={chains*T} ===", flush=True)
    for it in range(steps):
        burn = 30 if it == 0 else 2
        lib.rbmpp_sample(
            j2, n_rbm, params, chains, burn, T, 2, seed * 10000 + it,
            X_state, E_buf, O_buf.ctypes.data, None, ctypes.byref(acc)
        )
        m = np.median(E_buf)
        mad = np.median(np.abs(E_buf - m)) + 1e-9
        ok = np.isfinite(E_buf) & (np.abs(E_buf - m) < 20.0 * mad) & np.isfinite(O_buf).all(1)
        # Cosine-annealed learning rate
        lr = rate * (0.25 + 0.75 * 0.5 * (1.0 + np.cos(np.pi * it / max(1, steps - 1))))
        dv = opt.sr(O_buf[ok], E_buf[ok], lr, eps)
        # Clip parameter updates cleanly
        dv[:128] = np.clip(dv[:128], -0.08, 0.08)
        dv[128:] = np.clip(dv[128:], -0.05, 0.05)
        params += dv
        params[:128] /= np.abs(params[:128]).max()
        e_mean = float(E_buf[ok].mean() / N)
        hist.append(e_mean)
        if it >= int(steps * 0.75):
            tail_p.append(params.copy())
        if (it + 1) % 20 == 0 or it == steps - 1:
            print(f"  step {it+1:3d}: E/N {np.mean(hist[-20:]):.6f}  var/N {E_buf[ok].var()/N:.5f}  acc {acc.value:.3f}  {time.time()-t0:.1f}s", flush=True)

    p_final = np.mean(tail_p, axis=0) if tail_p else params
    p_final[:128] /= np.abs(p_final[:128]).max()

    # Two independent direct-sampling seeds (half from stored, half from random!)
    eval_results = []
    C_ev = 32; T_ev = 200  # 6,400 samples per seed
    for s_idx, ev_seed in enumerate((101, 202)):
        rng_ev = np.random.default_rng(ev_seed)
        X_ev = np.zeros((C_ev, N), dtype=np.int8)
        h = C_ev // 2
        X_ev[:h] = np.concatenate([X_state] * (h // len(X_state) + 1))[:h]
        for ch in range(h, C_ev):
            perm = rng_ev.permutation(N)
            X_ev[ch, perm[:32]] = 1
            X_ev[ch, perm[32:]] = -1
        E_ev = np.empty(C_ev * T_ev, dtype=np.float64)
        lib.rbmpp_sample(
            j2, n_rbm, p_final, C_ev, 60, T_ev, 2, ev_seed * 999,
            X_ev, E_ev, None, None, ctypes.byref(acc)
        )
        e_ch = E_ev.reshape(C_ev, T_ev).mean(axis=1) / N
        em = float(e_ch.mean())
        ese = float(e_ch.std(ddof=1) / np.sqrt(C_ev))
        hi = hill_index(E_ev / N)
        eval_results.append((em, ese, hi, acc.value))
        print(f"  EVAL seed {ev_seed}: E/N = {em:.6f}({ese:.6f}) | stored {e_ch[:h].mean():.6f} random {e_ch[h:].mean():.6f} | var/N {E_ev.var()/N:.5f} | Hill {hi:.2f} | acc {acc.value:.3f}", flush=True)

    # Pool two seeds
    w1, w2 = 1.0 / eval_results[0][1]**2, 1.0 / eval_results[1][1]**2
    epool = (w1 * eval_results[0][0] + w2 * eval_results[1][0]) / (w1 + w2)
    esepool = 1.0 / np.sqrt(w1 + w2)
    z_score = (epool - listed) / esepool
    print(f"  POOLED J2={j2}: E/N = {epool:.6f}({esepool:.6f}) vs listed {listed:.6f} | diff = {epool - listed:+.6f} ({z_score:+.2f} SE) | dt={time.time()-t0:.1f}s", flush=True)
    if out_path:
        np.savez(out_path, j2=j2, listed=listed, n_rbm=n_rbm, params=p_final, X_state=X_state, hist=hist, eval=eval_results)

if __name__ == "__main__":
    j2 = float(sys.argv[1]); listed = float(sys.argv[2])
    n_rbm = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    steps = int(sys.argv[4]) if len(sys.argv) > 4 else 160
    init_h = sys.argv[5] if len(sys.argv) > 5 else None
    out_p = sys.argv[6] if len(sys.argv) > 6 else f"ckpts/rbmpp_{j2:g}.npz"
    train_and_eval(j2, listed, n_rbm=n_rbm, steps=steps, init_host=init_h, out_path=out_p)
