"""reference values of the sum from the training engine: amplitudes from the sampler's own evaluation, signs from the plain evaluation; then compare with the package"""
import sys, os, numpy as np
sys.path.insert(0, "/home/claude/cs"); import hubbf as H, pbf, resplib as Q, loc, ctypes, importlib.util
st, d = pbf.load("/home/claude/cs/r/fU120.npz"); co, c0 = d["coef"], float(d["c0"]); g = st.geo; L = g.L; R = Q.Resp(st, single=False); LR = loc.Resp(st, (.4,), 1)
xs, ys = g.lat.x, g.lat.y
def shift(X, b):
    m = xs * g.ly + (ys + b) % g.ly; Y = np.zeros_like(X); Y[:, m] = X; s = np.ones(len(X))
    for t in (1, 2):
        for q in range(len(X)): p = m[np.flatnonzero(X[q] & t)]; s[q] *= (-1) ** int(np.triu(p[:, None] > p[None, :], 1).sum() % 2)      # inversions counted one by one
    return np.ascontiguousarray(Y), s
def one(X): y = X.copy(); l = R.run(co, c0, y, H.seeds(len(y), 1), ns=1, thin=0, eloc=False)[2][0]; f = LR.feat(X, h=False)[0].astype(float) @ co; return l, st.evaluate(X, eloc=False)[2] * np.sign(c0 + f)
z = np.load("/home/claude/pk/pkg/120/configs.npz"); x = z["x"]; X = (x[:, :L] + 2 * x[:, L:]).astype(np.int8); l, s = zip(*[(lambda Y, p: (lambda a: (a[0], a[1] * p))(one(Y)))(*shift(X, b)) for b in range(3)]); l, s = np.array(l), np.array(s)
dl = z["logpsi"] - l[0]; print("one position against its old reference", np.ptp(dl.real), "phase", np.abs(np.exp(1j * z["logpsi"].imag) * s[0] - (np.exp(1j * z["logpsi"].imag) * s[0])[0]).max())
t = l.max(0); a = (np.sqrt([1, 2, 1])[:, None] * s * np.exp(l - t)).sum(0); ref = t + np.log(np.abs(a)) + 1j * np.where(a < 0, np.pi, 0.0); np.savez("/home/claude/pk/pkg/120s/configs.npz", x=x, logpsi=ref); print("signs", np.sign(a)[:12], "share of the sum in the largest copy", np.median(np.exp(0) / np.abs(a)))
sp = importlib.util.spec_from_file_location("hs", "/home/claude/pk/pkg/120s/host_state.py"); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); f = m.build("/home/claude/pk/pkg/120s/state.npz"); v = f(x); print("package against reference: log", np.abs((v.real - ref.real) - (v.real - ref.real)[0]).max(), "sign", (np.cos(v.imag - ref.imag) * np.cos(v.imag - ref.imag)[0]).min())
