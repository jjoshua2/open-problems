"""Which function of the stiffness is wanted?  f.g(D).f and Tr h(D) with free g, h.  python spec.py thin width low high"""
import sys, time, numpy as np, modes, fit
t = time.time(); x, e = fit.load(thin=int(sys.argv[1])); a, lo, hi = map(float, sys.argv[2:5]); nb = 8; c = np.linspace(lo, hi, nb); b = modes.bumps(c, .9 * (c[1] - c[0])); one = [(lambda l: 1 + 0 * l, lambda l: 0 * l)]
s = fit.Set(x, e, [modes.pairs(x), modes.spectral(x, a, one + b, b, ["f"] * (nb + 1) + ["t"] * nb)]); P = s.names == "pair"
for lab, i in [("pairs + force", P | (s.names == "f")), ("pairs + trace", P | (s.names == "t")), ("pairs + both", P | True)]:
    for r in (1e-3, 1e-2): o = s.fit(i, r); print(f"a {a} {lab:14s} n {i.sum()} ridge {r:g} dE {o[0]:7.2f} +- {o[1]:.2f} ESS {o[2]:.2f} [{time.time()-t:.0f}s]", flush=True)
v = o[3]; l = np.linspace(lo, hi, 9); g = np.array([q[22] + sum(q[23 + i] * b[i][0](l) for i in range(nb)) for q in v]); h = np.array([sum(q[23 + nb + i] * b[i][0](l) for i in range(nb)) for q in v])
print("lambda", l.round(2)); print("g mean", g.mean(0).round(3), "\n  sd  ", g.std(0).round(3)); print("h mean", (h - h[:, [4]]).mean(0).round(3), "\n  sd  ", (h - h[:, [4]]).std(0).round(3))
