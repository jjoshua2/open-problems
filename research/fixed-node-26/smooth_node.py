"""One-number law with a factor that fades smoothly at the zeros: A = w tanh(q/w), q = (E_L - m)/(1 + |grad log psi|^2/c). Then two and three clocks. Uses $BANKS/le.npz."""
import numpy as np, fit, fn, localenergy as le, oneclock as oc
z = oc.z; X = z["x"].reshape(-1, 52).astype(float); s = le.s; E, GE = oc.E, oc.GE; m = oc.m
def grad2(X): o, a, b = s.parts(X); return np.stack([((a + b)**2).sum(1), (b * b).sum(1)], 1)
f = grad2(X); G = np.empty((len(X), 2, 52)); h = 1e-4
for i in range(52): d = np.zeros(52); d[i] = h; G[:, :, i] = (grad2(X + d) - grad2(X - d)) / (2 * h)
np.savez(fit.B + "/g2.npz", f=f, G=G); print("|grad log psi|^2 quantiles", np.quantile(f[:, 0], [.01, .1, .5, .9, .99]).round(0))
for k, nm, cs in ((1, "det", (50, 200, 800)), (0, "all", (200, 800, 3200))):
    for c in cs:
        for w in (4, 8):
            r = 1 / (1 + f[:, k] / c); q = (E - m) * r; gq = GE * r[:, None] - ((E - m) * r * r / c)[:, None] * G[:, k]; W = w * 177.; u = q / W
            oc.scan(f"{nm} c {c} w {w}", W * np.tanh(u), gq / np.cosh(u)[:, None]**2, (.0006, .0008, .001, .0012))
