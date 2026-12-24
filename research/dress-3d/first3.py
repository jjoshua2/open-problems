import sys, time, numpy as np, vmc3 as v, jstate3 as js, jax
N, rs = int(sys.argv[1]), float(sys.argv[2]); nm = sys.argv[2]; C = js.Cell(N, rs); P = v.published(C, f"/home/user/patunz/checkpoints/sc_{N}_P_{N//2}_{N//2}_{nm}.npz"); print({k: np.round(q, 3).tolist() for k, q in P.items() if k in "uhp"})
S = v.Sampler(C); ev = v.pmap(lambda P, x: {k: q for k, q in js.local(C, P, x).items() if k in ("E", "g2", "V", "lap", "val")}); x = v.start(C, 128, 1)
for tau in map(float, sys.argv[3].split(",")):
    t = time.time(); xs, a, _ = S(P, x, 1, 40, 40, 10, tau); t1 = time.time(); X = xs.reshape(-1, N, 3); o = {k: q.reshape(xs.shape[:2]) for k, q in ev(P, X).items()}; e = o["E"]; c = e - e.mean(1, keepdims=True); ac = [(c[:, k:] * c[:, :e.shape[1] - k]).mean() / (c * c).mean() for k in (1, 2, 4)]
    print(f"tau {tau}: E %.1f +- %.1f" % v.mean_se(e), f"sd {e.std():.0f} acc {a:.2f} rhat {v.rhat(e):.3f} {v.rhat(o['val']):.3f} autocorr {np.round(ac, 2)} [{t1-t:.0f}s sampling, {time.time()-t1:.0f}s energies] kinetic balance {np.mean(C.K*(o['lap']+2*o['g2'])):.1f}", flush=True); x = xs[:, -1]
