"""Pieces of the state's own local energy as extra smooth factors, psi e^{sum t_i E_i} (a first step of imaginary time with one clock per piece).
python localenergy.py samples_per_chain  ->  $BANKS/le.npz with values and gradients.  U = Up (pairs, shells) + Ut (three-electron field)."""
import sys, time, numpy as np, fn, modes, fit
K = fit.K; s = fn.load("nodes/params-26_30.npz"); s2 = s.copy(f=np.zeros_like(s.f)); cuts = (25., 100., 400., 1600.)
nm = ["V", "lapUp", "lapUt", "pp", "pt", "tt", "E_L"] + [f"{a}|{c:g}" for c in cuts for a in ("pS", "tS", "SS", "lapS")]
def F(X):
    o, a, b = s.parts(X); q, p, _ = s2.parts(X); t = a - p; d = lambda u, v: K * (u * v).sum(1); b2 = (b * b).sum(1); E = o[:, 5] - K * (o[:, 1] + o[:, 3] + ((a + b)**2).sum(1)); out = [o[:, 5], K * q[:, 1], K * (o[:, 1] - q[:, 1]), d(p, p), d(p, t), d(t, t), E]
    for c in cuts: r = 1 / (1 + b2 / c); out += [d(p, b) * r, d(t, b) * r, d(b, b) * r, K * (o[:, 3] + b2) * r]
    return np.stack(out, 1)
def make(X, h=1e-4):
    f = F(X); G = np.empty((len(X), len(nm), 52), np.float32)
    for i in range(52): d = np.zeros(52); d[i] = h; G[:, :, i] = (F(X + d) - F(X - d)) / (2 * h)
    return f.astype(np.float32), G, nm
if __name__ == "__main__":
    t = time.time(); T = int(sys.argv[1]); x, e = fit.load(thin=1); st = x.shape[1] // T; x, e = x[:, ::st], e[:, ::st]; X = x.reshape(-1, 52).astype(float); f, G, _ = make(X); np.savez(fit.B + "/le.npz", x=x, e=e, F=f, G=G); print("time", time.time() - t)
