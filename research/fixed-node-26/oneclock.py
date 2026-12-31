"""One-number law: psi e^{-t A}, A = w tanh((E_L - Ebar)/w), and the variant with the Laplacian pieces of the pair term slowed down by eta. No refit of anything else."""
import numpy as np, fit, localenergy as le
z = np.load(fit.B + "/le.npz"); e = z["e"].astype(float); C, T = e.shape; F, G = z["F"].astype(float), z["G"]; nm = le.nm; K = fit.K; e1 = e.ravel()
def scan(lab, f, g, ts=(.0002, .0004, .0006, .0008, .001, .0013)):
    g2 = K * (g.astype(float)**2).sum(1); o = []
    for t in ts:
        w = np.exp(-2 * t * (f - f.mean())); h = e1 + t * t * g2; W, Hh = (w).reshape(C, T), (w * h).reshape(C, T); fn = lambda i: Hh[i].sum() / W[i].sum() - e[i].mean(); al = np.arange(C); j = np.array([fn(np.delete(al, i)) for i in al]); o.append((fn(al), np.sqrt((C - 1) / C * ((j - j.mean())**2).sum()), w.sum()**2 / (w * w).sum() / len(w)))
    c = np.mean((f - f.mean()) * (e1 - e1.mean())); print(f"{lab:26s} first-order best t {1e3 * c / g2.mean():.3f}e-3 gain {-c * c / g2.mean():6.2f} | " + "  ".join(f"{1e3 * t:g}: {a:.1f}({b:.1f}) {s:.2f}" for t, (a, b, s) in zip(ts, o)), flush=True)
col = lambda k: (F[:, nm.index(k)], G[:, nm.index(k)]); E, GE = col("E_L"); m, sd = np.median(E), 177.
if __name__ == "__main__": print("largest |E_L - median| / sd:", np.sort(np.abs(E - m) / sd)[-5:].round(1))
for w in (1, 2, 4, 8, 1e6) if __name__ == "__main__" else (): u = (E - m) / (w * sd); scan(f"E_L capped at {w:g} sd", w * sd * np.tanh(u), GE / np.cosh(np.minimum(np.abs(u), 300))[:, None]**2)
def combo(d): return sum(v * col(k)[0] for k, v in d.items()), sum(v * col(k)[1] for k, v in d.items())
for c in (100, 400) if __name__ == "__main__" else ():
    for eta in (0, .3, .5, 1): scan(f"cut {c} slow pair lap {eta}", *combo({"V": 1, "lapUp": -eta, "lapUt": -eta, "pp": -1, "pt": -2, "tt": -1, f"pS|{c}": -2, f"tS|{c}": -2, f"lapS|{c}": -1, f"SS|{c}": 0}))
if __name__ == "__main__": scan("smooth part only, eta .4", *combo({"V": 1, "lapUp": -.4, "lapUt": -.4, "pp": -1, "pt": -2, "tt": -1}))
