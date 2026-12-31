"""Exact energy of the infinite Hubbard chain (Lieb-Wu integral equation for n <= 1) against the line value + mu n of chain_U8, at all densities."""
import json
import numpy as np
U, u = 8., 2.
x, w = np.polynomial.legendre.leggauss(400)
def R(d):                                                                 # int_0^inf cos(w d) / (1 + e^(2 u w)) dw / pi
    t = (x + 1) * 10.; return (np.cos(np.multiply.outer(d, t)) / (1 + np.exp(2 * u * t))) @ w * 10. / np.pi
c = json.load(open("../certificates/floors.json"))["chain_U8"]; mu = 1.2485; gaps = []
for Q in np.linspace(.1, np.pi, 60):
    y, v = np.polynomial.legendre.leggauss(80); k, v = y * Q, v * Q
    rho = np.linalg.solve(np.eye(80) - np.cos(k)[:, None] * R(np.sin(k)[:, None] - np.sin(k)[None]) * v[None], np.full(80, 1 / (2 * np.pi)))
    n, e = v @ rho, -2 * v @ (rho * np.cos(k)); gaps.append((e - (c + mu * n), n, e))
print("half filling: n = %.8f, e = %.8f (known -0.32753)" % (gaps[-1][1], gaps[-1][2])); g = min(gaps); print("closest: exact - floor = %.6f at n = %.4f (exact %.6f)" % g)
i = np.argsort([a[1] for a in gaps]); print("at n = 5/6: exact %.6f, floor %.6f, open chain of 24 sites (benchmark) -0.563100" % (np.interp(5 / 6, [gaps[j][1] for j in i], [gaps[j][2] for j in i]), c + mu * 5 / 6))
