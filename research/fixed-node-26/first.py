"""Baseline sampling, then paired reweighting onto the exchange-dressed state (zero-parameter law, scale lam)."""
import os, time, numpy as np, fn
BANKS = os.environ.get("BANKS", "/home/user/banks")
s = fn.load("nodes/params-26_30.npz"); t = time.time()
try: xs, o = np.load(BANKS + "/base17x.npy"), np.load(BANKS + "/base17o.npy")
except FileNotFoundError:
    xs, o, a = s.vmc(fn.start(64, 11), 101, 4000, 600, 40, .13); print("acceptance", a.mean(), "time", time.time() - t)
    np.save(BANKS + "/base17x.npy", xs); np.save(BANKS + "/base17o.npy", o)
print("E, V-free", fn.mean_se(o[:, :, 4]), "sd", o[:, :, 4].std(), "Rhat E", fn.rhat(o[:, :, 4]), "Rhat log", fn.rhat(o[:, :, 0]))
e = o[:, :, 4]; c = e - e.mean(1, keepdims=True); print("autocorr", [round((c[:, k:] * c[:, :-k]).mean() / (c * c).mean(), 3) for k in (1, 2, 4, 8)])
X = xs[:, ::3]; b = o[:, ::3]; sh = b.shape[:2]
def paired(st):
    q, _ = st.ev(X); q = q.reshape(*sh, 6); r = q[..., 1] * b[..., 1] * np.exp(q[..., 0] - b[..., 0]); w = r * r
    d = lambda i: (w[i] * q[i, :, 4]).sum() / w[i].sum() - b[i, :, 4].mean()
    al = np.arange(sh[0]); full = d(al); j = np.array([d(np.delete(al, k)) for k in al]); n = len(al)
    return full, np.sqrt((n - 1) / n * ((j - j.mean())**2).sum()), w.sum()**2 / (w * w).sum() / w.size, (r < 0).mean()
# mean of Q under each kappa shape: find the centring q0 so that <sum kappa (Q-q0)> = 0
kk = s.with_c({20: 1.}, 2)
rr = np.linspace(.2, fn.L / 2, 12); 
import ctypes
f = np.zeros((2, 9)); 
b0 = s.b
def u(sp, r):
    a = b0[sp * 8:sp * 8 + 8]; rc = 30 * fn.L / 2; g = 1 / 3 if sp == 0 else 1.; co = np.concatenate([a[:1], [(3 * rc**2 * a[0] - g) / rc**3], a[1:]]); R = 30 * r
    return (R - rc)**3 * sum(c * R**l for l, c in enumerate(co))
print("r/rs   ", np.round(rr, 2)); print("ua - up", np.round(u(1, rr) - u(0, rr), 4))
for q0 in (0., .0769):
    for lam in (-.5, .25, .5, 1., 1.5): print("law, centre", q0, "scale", lam, "dE %.2f +- %.2f  ESS %.3f  flipped %.4f" % paired(s.with_c({20: lam, 26: q0}, 2)), flush=True)
for l, w in enumerate((.68, .95, 1.35, 1.9, 2.7)):
    for a in (-.1, .1): print("free width", w, a, "dE %.2f +- %.2f  ESS %.3f  flipped %.4f" % paired(s.with_c({21 + l: a, 26: .0769}, 2)), flush=True)
