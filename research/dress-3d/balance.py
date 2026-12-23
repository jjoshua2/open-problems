"""Two estimators of the kinetic energy of a parent: K <|grad log psi|^2> and -K <lap log psi>/... must agree: K <lap + 2 |grad|^2> = 0"""
import sys, numpy as np, fn3
from vmc3 import mean_se
for a in sys.argv[1:]:
    n, rs = a.split("/")[-1][6:-4].split("_")[:2]; g = fn3.Gas(int(n), float(rs)); z = np.load(a); P = {k: z[k] for k in fn3.KEYS}; o = g.ev(P, g.sample(P, z["x"], 77, 20, 100, 10, .06)[0]); print(a, "E %.1f +- %.1f" % mean_se(o["E"]), "balance %.1f +- %.1f" % mean_se(g.K * (o["lap"] + 2 * o["g2"])), "with squared gradient %.1f +- %.1f" % mean_se(o["V"] + g.K * o["g2"]), "V %.1f" % o["V"].mean())
