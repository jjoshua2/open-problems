"""Shape of the switch between exponential and Lanczos form, on a stored table (scan.py).  a = 1 / (1 + (R/q)^p + |v/k|^p + |u/c|^p)
python shape.py cell table.npz"""
import sys, numpy as np, cells, scipy.optimize as so
name = sys.argv[1]; z = np.load(sys.argv[2]); T = z["T"]; X = z["X"]; tw = z["tw"]; L, M, b, J = cells.cell(name); N = L * M; b = np.array(b); d = (np.where(X[:, b[:, 0]] == X[:, b[:, 1]], 1, -1) * J / 4).sum(1)
bad = ~np.isfinite(T).all(-1) | (T[..., 1] > 1e14); T[bad] = T[:, -1:].repeat(T.shape[1], 1)[bad]; T[..., 3][bad] = 0; import second; F0 = np.sqrt(second.F2(T[:, -1], *tw)**2 + tw[6]**2); C = 64; med = np.median(T[:, -1, 1]); iq = np.median(np.abs(T[:, -1, 2] - tw[4]))
E, R, W, h = (np.ascontiguousarray(T[..., i]) for i in range(4)); act = h != 0; act[:, -1] = True; I = np.nonzero(act); E, R, W, h = E[I], R[I], W[I], h[I]; last = I[1] == T.shape[1] - 1
iE = np.median(np.abs(T[:, -1, 0] - tw[1])); FORM = sys.argv[3]; S2 = float(sys.argv[4]) if len(sys.argv) > 4 else 0
def F(t, m, s, q, k, c, p):
    u = E - m; v = W - tw[4]; r = R - c * med if "0" in FORM else R; r = np.maximum(r, 0) if "0" in FORM else r; a = 1 / (1 + (r / q)**p + np.abs(v / k)**p); y = s / (1 + 1e-10 * (R / q)**2); b = (1 - a)**2 if "B" in FORM else 1 - a
    if "P" in FORM: return 1 - t * u + y * (v + u * u)
    if "C" in FORM: s2 = s * S2 if S2 else .5 * t * t; P = 1 - t * u + s2 / (1 + 1e-10 * (R / q)**2) * (v + u * u); return np.sign(P) * np.exp((1 - a) * np.log(np.abs(P) + 1e-300) + a * np.clip(-t * u + s * v, -300, 300))
    return np.exp(np.minimum(300, a * (-t * u + y * v))) * (1 + (1 - a) * (-t * u + y * v) + b * y * u * u)
def ev(par, p, full=False):
    f = F(par[0], tw[1] + par[1], par[2], med * np.exp(par[3]), iq * np.exp(par[4]), par[5], p); f0 = f[last]; num = d * f0 + np.bincount(I[0], f * h * ~last, len(X)); w = (f0 / F0)**2; e = num / f0 / N; en = (w * e).reshape(C, -1).sum(1); ww = w.reshape(C, -1).sum(1); m = en.sum() / ww.sum(); var = (w * (e - m)**2).sum() / w.sum() * N
    if full: j = np.array([(en.sum() - en[i]) / (ww.sum() - ww[i]) for i in range(C)]); return m, np.sqrt((C - 1) / C * ((j - j.mean())**2).sum()), var, w.sum()**2 / (w * w).sum() / len(w)
    return m + .05 * var
for p in (4,):
    best = None
    for st in (np.array([.5, 0., .055, 1., 1.8, 1.]),):
        r = so.minimize(ev, st, args=(p,), method="Nelder-Mead", options=dict(maxfev=130, initial_simplex=st + np.vstack([np.zeros(6), np.diag([.08, 2., .015, .7, .7, .5])])))
        if best is None or r.fun < best.fun: best = r
    x = best.x; print(name, FORM, S2, "p", p, "t %.3f dm %.2f s %.4f q/N %.3f k/sqrtN %.3f c %.2f" % (x[0], x[1], x[2], med * np.exp(x[3]) / N, iq * np.exp(x[4]) / N**.5, x[5]), "E %.6f(%.6f) var/N %.4f eff %.2f" % ev(x, p, True), flush=True)
    if "P" in FORM: break
