"""Newton steps for the front state, alone or under a fixed factor exp(-T A) (T, D and the reference state stay as given).
A change delta of the parameters multiplies psi by 1 + delta . O, O = d log psi / d theta, and moves the energy by 2 f . delta + delta G delta:
f = cov(E_L + K|grad chi|^2, O) + K <grad chi . grad O>,  G = K <grad O . grad O>,  chi = -T A.   Each step solves (G + damp K S) delta = -f, S = cov(O, O),
mode by mode, each mode shrunk by its noise over chains.
grad O enters through differences along one random direction per sample (G) and along grad chi (f)."""
import time, numpy as np, fn3
def masks(g, names): P = {k: np.full(np.shape(v), float(k in names)) for k, v in fn3.js.init().items()}; return g.flat(P) > 0
def step(g, P, X, on, T=0., D=None, ref=None, damp=.1, h=1e-4, seed=0, chains=256):
    K = g.K; e = g.ev(P, X)["E"]; O = g.derivs(P, X)[:, on]; n = len(X); R = 0; u = np.random.default_rng(seed).normal(size=X.shape); u /= np.sqrt((u * u).sum((1, 2)))[:, None, None]
    dO = (g.derivs(P, X + h * u) - g.derivs(P, X - h * u))[:, on] / (2 * h)
    if T:
        _, G = g.factor(ref, D, X, nd=0, grad=True); v = -T * G; m = np.sqrt((v * v).sum((1, 2))) + 1e-12; q = h / m; R = (g.derivs(P, X + q[:, None, None] * v) - g.derivs(P, X - q[:, None, None] * v))[:, on] / (2 * q[:, None]); e = e + K * m**2; lo, hi = np.quantile(R, [.0005, .9995], axis=0); R = np.clip(R, lo, hi)
    md = np.median(e); s = 1.4826 * np.median(np.abs(e - md)); ec = np.clip(e, md - 10 * s, md + 10 * s); Oc = O - O.mean(0); F = Oc * (ec - ec.mean())[:, None] + K * R; f = F.mean(0); F = F.reshape(chains, -1, F.shape[1]).mean(1); S = Oc.T @ Oc / n; r = (dO * dO).sum(1) / (dO * dO).mean(0).sum(); keep = r < np.quantile(r, .999); dO = dO[keep]; G = K * g.H * dO.T @ dO / len(dO)
    A = G + damp * K * S; d = np.sqrt(np.diag(A)) + 1e-12; l, Q = np.linalg.eigh(A / d[:, None] / d); y = Q.T @ (f / d); sy = (F / d @ Q).std(0) / np.sqrt(chains); dt = -Q @ (y / np.maximum(l, 1e-7) * np.maximum(0, 1 - (sy / y)**2)) / d; return dt, max(np.sqrt(dt @ S @ dt), np.quantile(np.abs(Oc @ dt), .999) / 4), f @ dt, e
def run(g, P, names, its, x, tau, seed, draws=64, thin=5, rate=.7, T=0., D=None, ref=None, damp=.1, avg=.5, cap=.3, log=1, save=None):
    on = masks(g, names); th = g.flat(P); hist = []; keep = []; t0 = time.time()
    for it in range(its):
        P = g.unflat(th); xs, a = g.sample(P, x, seed + it, 8, draws, thin, tau, **(dict(T=T, D=D, ref=ref) if T else {})); x = xs[:, -1]; dt, q, gain, e = step(g, P, xs.reshape(-1, g.N, 3), on, T, D, ref, damp, seed=seed + it, chains=len(xs)); r = rate * min(1, cap / q); c = e.reshape(len(xs), -1).mean(1); hist.append((e.mean(), c.std() / np.sqrt(len(c)), e.std()))
        if it >= its * (1 - avg): keep.append(th)
        if it % log == log - 1: print(f"it {it+1:4d} E {hist[-1][0]:10.1f} +- {hist[-1][1]:.1f} sd {e.std():.0f} step {q:.3f} forecast {gain:.1f} acc {np.round(a, 2)} [{time.time() - t0:.0f}s]", flush=True)
        th = th.copy(); th[on] += r * dt
        if save: save(g.unflat(np.mean(keep, 0) if keep else th), x, np.array(hist))
    return g.unflat(np.mean(keep, 0) if keep else th), x, np.array(hist)
