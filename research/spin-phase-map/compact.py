"""Rewrite a pair state so that its amplitudes are short-ranged, without changing the state.
With one spin on every site the state is psi = det f(up sites, down sites), so (a) the diagonal of f never enters, and (b) by Jacobi's identity for complementary minors
inv(f) gives the same amplitudes up to one constant.  Hence f and inv(f + D) are the same state for every diagonal D.  D (16 numbers, one per site of the cubic cell) is chosen
to make inv(f + D) as short-ranged as possible; the step is repeated.
python3 compact.py in.npz out.npz [rounds] [starts]"""
import sys, numpy as np, wide, carry
from scipy.optimize import minimize
def dist(B): v = carry.images(B); return np.min([np.linalg.norm(B.pos[None] - B.pos[:, None] + w, axis=2) for w in v], 0)
def cells(B): p = [tuple(np.rint((q - np.floor(q + 1e-7)) * 8).astype(int)) for q in B.pos]; u = sorted(set(p)); return np.array([u.index(q) for q in p])
def cost(D, f, c, w):
    """share of squared amplitude weighted by w (grows with distance), and its gradient"""
    g = np.linalg.inv(f + np.diag(D[c])); o = g * g; np.fill_diagonal(o, 0); n = o.sum(); L = (o * w).sum() / n; h = 2 * g * (w - L) / n; np.fill_diagonal(h, 0)
    k = -(g.T @ h @ g.T); return np.log(L), np.bincount(c, np.diag(k)) / L
def compact(B, f, rounds=3, starts=12, seed=0):
    d = dist(B); c = cells(B); w = np.clip(d - .36, 0, None)**2; r = np.random.default_rng(seed); share = lambda g: float((g * g * w)[d > .1].sum() / (g * g)[d > .1].sum()); print("range measure at the start %.4f" % share(f))
    for k in range(rounds):
        best = None
        for s in range(starts):
            m = minimize(cost, r.standard_normal(c.max() + 1) * r.choice([.3, 1, 3]) * np.abs(f).max(), args=(f, c, w), jac=True, method="BFGS", options=dict(maxiter=300))
            if best is None or m.fun < best.fun: best = m
        g = np.linalg.inv(f + np.diag(best.x[c])); np.fill_diagonal(g, 0); g = (g + g.T) / 2; g /= np.abs(g).max(); print("round", k, "%.4f" % share(g), flush=True)
        if share(g) > .995 * share(f): break
        f = g
    return f
if __name__ == "__main__":
    z = np.load(sys.argv[1]); B = wide.Box(str(z["box"])); f = z["f"].astype(float); np.fill_diagonal(f, 0); g = compact(B, f, *map(int, sys.argv[3:5])); x = z["x"]; up = [np.nonzero(q > 0)[0] for q in x]; dn = [np.nonzero(q < 0)[0] for q in x]
    a = [np.linalg.slogdet(f[np.ix_(u, v)]) for u, v in zip(up, dn)]; b = [np.linalg.slogdet(g[np.ix_(u, v)]) for u, v in zip(up, dn)]; q = np.array([i[1] - j[1] for i, j in zip(a, b)]); s = {int(i[0] * j[0]) for i, j in zip(a, b)}
    print("same state on the saved walkers: log ratio varies by %.1e, relative signs %s" % (np.ptp(q), s)); d = dist(B); print("share of f^2 by distance", [round(float((g[(d > l) & (d <= h)]**2).sum() / (g[d > .1]**2).sum()), 4) for l, h in ((.1, .36), (.36, .62), (.62, .8), (.8, .96), (.96, 1.2), (1.2, 2))])
    y = dict(z); y["f"] = g; np.savez_compressed(sys.argv[2], **y)
