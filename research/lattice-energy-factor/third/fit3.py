"""python fit3.py table4.npz cell     gain from the third term K of imaginary time over the second-order factor, next to plain powers of the lower terms"""
import sys, numpy as np; from terms import Fit, cross; import hosts, second
z = np.load(sys.argv[1]); c, _, tw, _ = hosts.cell(sys.argv[2]); X, o, C = z["X"], z["o"], int(z["C"]); K = o[..., 4]; K0 = K[:, -1]; med = np.median(K0); sp = np.median(abs(K0 - med)); u = o[..., 0] - tw[1]; v = o[..., 2] - tw[4]; T = lambda y, k: k * np.tanh(np.nan_to_num(y, posinf=1e30, neginf=-1e30) / k)
names, Z = [], []
def add(n, y): names.append(n); Z.append(np.where(np.isfinite(y), y, 0))
for k in (1.5, 3, 6, 12): add(f"K<{k}", T(K - med, k * sp))
add("u2", T(u * u, 30)); add("uv", T(u * v, 60)); add("v2", T(v * v, 150)); add("u3", T(u**3, 90)); add("R", T(np.log(o[..., 1] + 1e-9) - np.log(tw[2]), 2))
F = Fit(c, o, X, np.stack(Z, -1), tw, C); base = [0, 1]; print(sys.argv[2], len(X), "samples, K median %.2f spread %.2f" % (med, sp), "start %.6f(%.6f)" % F.value(np.r_[tw[0], tw[3], np.zeros(len(Z))], np.arange(C))[:2])
for s in [[k] for k in range(len(Z))] + [[4, 5, 6, 7, 8], [1, 8], [2, 8], [1, 4, 5, 6, 7, 8], [2, 4, 5, 6, 7, 8]]:
    g = cross(F, base + [2 + k for k in s], base); p = F.opt(base + [2 + k for k in s], np.arange(C)); print("+".join(names[k] for k in s), "gain %.0f(%.0f)e-6  share %.2f  E %.6f base %.6f" % (g[0] * 1e6, g[1] * 1e6, g[2], *g[3]), "| all chains %.6f" % F.value(p, np.arange(C))[0], np.round(np.r_[p[:2], [p[2 + k] / F.sc[k] for k in s]], 5), flush=True)
