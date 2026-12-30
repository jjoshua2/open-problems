"""python bondfit.py cell chains samples tol out.npz [reg]     as bonds.py, but the tables are reduced to the energies per bond kind on the way, so many samples fit in memory"""
import sys, time, numpy as np; from collect import *; from bonds import kinds, feats; from terms import Fit, cross
def collect(name, C, n, tol, seed=51, thin=4, burn=80):
    c, x, tw, _ = hosts.cell(name); nr = second.near(c, -1); k, g = kinds(c, tol); x = np.concatenate([x] * (C // len(x) + 1))[:C]; x, _, a, xs = second.run2(c, nr, x, tw, seed, burn, n, thin, 0); X = xs.reshape(-1, c.N); O, Z = [], []; m = max(16, int(4e8 / (len(c.bi) + 1) / len(c.bi) / 4))
    for s in range(0, len(X), m): o, H = table3(c, nr, X[s:s + m]); O.append(o); Z.append(feats(c, X[s:s + m], H, k))
    return c, tw, k, g, X, np.concatenate(O), np.concatenate(Z)
if __name__ == "__main__":
    t0 = time.time(); C, n = int(sys.argv[2]), int(sys.argv[3]); c, tw, k, g, X, o, Z = collect(sys.argv[1], C, n, float(sys.argv[4])); np.savez(sys.argv[5], X=X.astype(np.int8), o=o, Z=Z, tw=tw, C=C, k=k); print(sys.argv[1], len(X), "samples, kinds", np.bincount(k), "%.0f s" % (time.time() - t0), flush=True)
    F = Fit(c, o, X, Z, tw, C); K = k.max() + 1; B = list(range(K - 1))
    for reg in (.3, 3.):
        f0 = Fit.opt; F.opt = lambda fr, sel, it=8: f0(F, fr, sel, it, reg)
        for nm, s in (("bond kinds", B), ("D", [K]), ("WD", [K + 1]), ("D, WD", [K, K + 1]), ("all", B + [K, K + 1])):
            r = cross(F, [0, 1] + [2 + a for a in s], [0, 1]); p = F.opt([0, 1] + [2 + a for a in s], np.arange(C)); print("reg %.1f %s: change %.0f(%.0f)e-6 share %.2f E %.6f base %.6f" % (reg, nm, r[0] * 1e6, r[1] * 1e6, r[2], *r[3]), "| all chains %.6f" % F.value(p, np.arange(C))[0], np.round(np.r_[p[:2], p[2:] / F.sc], 4), "%.0f s" % (time.time() - t0), flush=True)
