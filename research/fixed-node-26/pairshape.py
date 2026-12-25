"""How well smooth periodic functions reproduce the pair polynomials: u(r) = cusp r exp(-r^2/b^2) + sum_k a_k exp(-t/w_k^2), eta(r) = sum_k h_k exp(-t/w_k^2)."""
import numpy as np, fn, base42
def poly(s, sp, e, r):
    rc = fn.L / 2; f = np.zeros(9)
    for j in range(8): l = j + (1 if (e == 0 and j > 0) else 0); f[l] = s.b[(e * 2 + sp) * 8 + j] * s.rs**(l + 3)
    if e == 0: f[1] = (3 * rc**2 * f[0] - s.rs / (3. if sp == 0 else 1.)) / rc**3
    return np.where(r < rc, (r - rc)**3 * sum(f[l] * r**l for l in range(9)), 0)
W = np.array([.45, .65, .95, 1.35, 1.9, 2.7, 3.8]); BC = 1.
def basis(X):  # X (M,2) separations
    k = 2 * np.pi / fn.L; v = 1 - np.cos(k * X); t = 2 * (v * (1 + v / 6 + 2 * v * v / 45)).sum(-1) / k**2; return np.exp(-t[:, None] / W**2)
def fit(s, sp, e):
    g = np.linspace(-.5, .5, 121) * fn.L; X = np.stack(np.meshgrid(g, g), -1).reshape(-1, 2); r = np.sqrt((X**2).sum(1)); y = poly(s, sp, e, r); c = 0
    if e == 0: c = s.rs / (3. if sp == 0 else 1.) ; c = c * -1 * -1
    lin = np.gradient(poly(s, sp, 0, np.array([0, 1e-5])), 1e-5)[0] if e == 0 else 0; y0 = lin * r * np.exp(-r * r / BC**2); w = np.clip(1 - np.exp(-(r / .75)**4), 1e-3, 1); A = np.c_[basis(X), np.ones(len(X))] if e == 0 else basis(X); q = np.linalg.lstsq(A * w[:, None], (y - y0) * w, rcond=1e-9)[0]
    d = A @ q + y0 - y; d -= (w * d).sum() / w.sum(); return q, lin, d, r, y
if __name__ == "__main__":
    for nm, s in ([("26", fn.load("nodes/params-26_30.npz"))] if fn.N == 26 else [("42", base42.state(0))]):
        for e in (0, 1):
            for sp in (0, 1): q, lin, d, r, y = fit(s, sp, e); print(nm, "u" if e == 0 else "eta", "same" if sp == 0 else "anti", "slope at 0 %.2f" % lin, "value at 0, 1, 2 rs", np.round([y[np.argmin(abs(r - z))] for z in (0, 1, 2)], 4), "misfit beyond .8 rs: max %.4f rms %.5f" % (abs(d[r > .8]).max(), d[r > .8].std()), "coef", q.round(3))
