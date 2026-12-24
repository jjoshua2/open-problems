"""checks: shared derivatives against finite differences of log psi, and symmetry of the mapped states, on three cells"""
import numpy as np, joint as J, hubbf as H
r = J.Ref(); print("numbers", r.n, r.P); rng = np.random.default_rng(3)
for lx, ly, n in [(6, 16, 42), (8, 16, 56), (6, 32, 84)]:
    c = J.Cell(r, lx, ly, n); th = r.th0 + 0.02 * rng.standard_normal(r.P); Phi = c.rotate(c.Phi0, 0.02 * rng.standard_normal(r.n["O"])); st = c.state(th, Phi); x = H.random_conf(c.g.lat, 6, n, n, 1); st.run(x, H.seeds(6, 1), seeded=False, burn=30, eloc=False)
    b = st.evaluate(x, eloc=False)[1]; print(lx, ly, "gap", round(c.gap, 4), "symmetry", [f"{abs(st.evaluate(np.ascontiguousarray(_p(x, m)), eloc=False)[1] - b).max():.1e}" for m, _ in c.g.gen for _p in [lambda x, m: (lambda z: (z.__setitem__((slice(None), m), x), z)[1])(np.empty_like(x))]])
    O, bad = c.deriv(st, x, np.ones(r.P)); worst = {}
    for q in J.TAB + ("O", "J"):
        d = np.zeros(r.P); d[r.sl(q)] = rng.standard_normal(r.n[q]); h = 1e-5
        f = lambda s: c.state(th + s * d, c.rotate(Phi, s * d[r.sl("O")]) if q == "O" else Phi).evaluate(x, eloc=False)[1]
        if q == "O":                                   # qr changes the norm: compare differences between configurations
            a, e = (f(h) - f(-h)) / 2 / h, O @ d; a, e = a - a.mean(), e - e.mean()
        else: a, e = (f(h) - f(-h)) / 2 / h, O @ d
        worst[q] = f"{abs(a - e).max() / abs(a).max():.1e}"
    print("  derivative errors", worst, bad)
