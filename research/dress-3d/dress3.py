"""Dress a state with its own local energy: psi' = psi exp(-t A), A read S/2 along the drift path (jstate3.factor).
python dress3.py predict parent.npz electrons rs tau        every number of the factor and the forecast, from samples of the parent alone -> *_forecast.json
python dress3.py direct  parent.npz electrons rs tau seed   samples the dressed state with exactly those numbers -> *_direct.json
Gain: <e^{2 chi}(E_L + K|grad chi|^2)>/<e^{2 chi}> - <E_L> in the forecast; in the direct run the parent's energy is reweighted back from the same samples."""
import json, sys, time, numpy as np, fn3
from vmc3 import jack, mean_se, rhat
def settings(o, a0=fn3.js.A0): e = o["E"]; return [5.93 * np.median(np.abs(e - np.median(e))), np.median(e), 2 * np.median(o["g2"]), a0]
def scan(g, P, xs, times, nd=6, a0=fn3.js.A0, D=None):
    """for each path time S: first-order optimum t, forecast at t, forecast at t = S"""
    o = g.ev(P, xs); e = o["E"]; C = len(e); D = D or settings(g.ev(P, xs, a0), a0); r = []
    for S in times:
        A, G = g.factor(P, [S, *D], xs, nd)[:2]; A = A - A.mean(); f = (A * (e - e.mean())).mean(); q = g.K * G.mean(); t = f / q
        def gain(t): w = np.exp(-2 * t * A); h = e + t * t * g.K * G; return *jack(lambda i: (w[i] * h[i]).sum() / w[i].sum() - e[i].mean(), C), float(w.sum()**2 / (w * w).sum() / w.size)
        r.append(dict(S=float(S), t=float(t), at_t=gain(t), at_S=gain(S) if S > 0 else None, first_order=float(-f * t)))
    return D, r, e
if __name__ == "__main__":
    mode, path, N, rs, tau = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]); g = fn3.Gas(N, rs); z = np.load(path); P = {k: z[k] for k in fn3.KEYS}; name = path[:-4]; t0 = time.time()
    if mode == "predict":
        draws, unit = int(sys.argv[6]) if len(sys.argv) > 6 else 60, 1 / (4 * g.K); xs, a = g.sample(P, z["x"], 11, 20, draws, 20, tau); D, r, e = scan(g, P, xs, unit * np.array(json.loads(sys.argv[7]) if len(sys.argv) > 7 else [0, .1, .2, .3, .45, .6, .8, 1.]))
        for q in r: print("S %.2e t %.2e  gain at t %.1f +- %.1f (ESS %.2f)" % (q["S"], q["t"], *q["at_t"]), " at t = S" if q["at_S"] else "", *np.round(q["at_S"] or [], 2), " first order %.1f" % q["first_order"])
        b = min(r, key=lambda q: q["at_t"][0]); out = dict(electrons=N, rs=rs, D=[b["S"], *map(float, D)], T=b["t"], forecast=b["at_t"], local_at_zero_path=r[0]["at_t"], parent=mean_se(e), parent_sd=float(e.std()), samples=int(e.size), scan=r); json.dump(out, open(name + "_forecast.json", "w"), indent=1); print("chosen S %.2e T %.2e, parent E %.1f +- %.1f sd %.0f rhat %.4f" % (b["S"], b["t"], *mean_se(e), e.std(), rhat(e)), "[%.0fs]" % (time.time() - t0))
    else:
        q = json.load(open(name + "_forecast.json")); D, T, seed = q["D"], q["T"], int(sys.argv[6]); draws = int(sys.argv[7]) if len(sys.argv) > 7 else 60; xs, a = g.sample(P, z["x"], seed, 40, draws, 20, tau, T=T, D=D); o = g.ev(P, xs); e = o["E"]; A, G = g.factor(P, D, xs, 6, seed=seed)[:2]; h = e + T * T * g.K * G; w = np.exp(2 * T * (A - A.mean())); al = range(len(e))
        n = 4096; k = np.random.default_rng(seed).choice(e.size, min(n, e.size), replace=False); X = xs.reshape(-1, N, 3)[k]; f = g.factor(P, D, X, 0); loc = e.ravel()[k] - g.K * (-T * f[2] + T * T * f[1] - 2 * T * f[3]); dif = loc - (e.ravel()[k] + T * T * g.K * f[1])
        out = dict(seed=seed, gain=jack(lambda i: h[i].mean() - (w[i] * e[i]).sum() / w[i].sum(), len(e)), energy=mean_se(h), energy_local=[float(loc.mean()), float(loc.std() / np.sqrt(len(loc)))], local_minus_gradient_form=[float(dif.mean()), float(dif.std() / np.sqrt(len(dif)))], sd_local=float(loc.std()), sd_local_parent=float(e.std()), rhat=[rhat(h), rhat(o["val"])], acceptance=a.tolist(), ess_back=float(w.sum()**2 / (w * w).sum() / w.size), samples=int(e.size), forecast=q["forecast"]); json.dump(out, open(f"{name}_direct{seed}.json", "w"), indent=1); print(json.dumps(out), "[%.0fs]" % (time.time() - t0))
