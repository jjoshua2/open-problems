"""First harmonics of the hole density (period lam) and of the staggered moment (period 2 lam): is charge = a * spin^2? landau.py files... ; published profiles from published.py"""
import sys, numpy as np, molecular as mo, published as pu
def amp(h, m, site=False):
    n = len(m); y = np.arange(n) + (0 if site else .5); lam = 2 * (n - 1) if site else 2 * n; w = np.r_[1, 2 * np.ones(n - 2), 1] / lam if site else np.ones(n) / n; return 2 * (w * h * np.cos(2 * np.pi * y / lam)).sum(), 2 * (w * m * np.sin(np.pi * y / lam)).sum(), lam
if __name__ == "__main__":
    R = {f.split("/")[-1][:-4]: amp(1 - q[0], q[2]) for f in sys.argv[1:] for q in [mo.data(f)]}; Q = {k: amp(*map(np.array, v), st) for D, st in ((pu.DATA, False), (pu.SITE, True)) for k, v in D.items()}
    for k, (c, m, lam) in {**R, **Q}.items(): print(f"{k:11s} period {lam:2d}  charge {c:.4f}  spin {m:.4f}  charge / spin^2 {c / m ** 2:.3f}")
    for name, S in (("four published methods", Q), ("published and ours, period 8, U = 8", {**Q, **{k: v for k, v in R.items() if k in ("a16_ext", "a16_onsite", "b32_all")}})):
        c, m = np.array([v[:2] for v in S.values()]).T; p = np.polyfit(np.log(m), np.log(c), 1); r = c / m ** 2; print(f"{name}: exponent {p[0]:.2f}, charge / spin^2 = {r.mean():.3f}, spread {r.std(ddof=1):.3f}; charge varies by {c.max() / c.min():.1f}x")
