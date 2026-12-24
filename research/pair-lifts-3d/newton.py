"""Newton steps for the front state with the right curvature for the parameters that move its zeros.

A change delta multiplies psi by 1 + delta . O, O = d log psi / d theta, and moves the energy by 2 f . delta + delta G delta.  For parameters of the positive factor
G = K <grad O . grad O>.  Next to a zero, a parameter that moves the zero has O ~ 1 / distance; the integration by parts behind that form then leaves out a surface term, and the
form is much too large: it holds the zeros still.  Between two such parameters this uses the energy itself,
G = K <grad(psi O) . grad(psi O) / psi^2> + <(V - E) O O>,   with the smooth product psi O differentiated along one random direction per sample.
Samples come from psi^2 (1 + guide |grad log psi|^2) and carry weights, because E_L and O both diverge at the zeros.

python newton.py in.npz out.npz electrons rs iterations tau "terms" draws      env OLD=1 keeps the old curvature, for comparison"""
import os, sys, time, numpy as np, fn3, vmc3
MOVES = ("h", "orb", "flow", "lift")   # parameters that move the zeros
def masks(g, names):
    """which of the flat parameters belong to these groups; lifts only as far as there are classes"""
    P = {k: np.full(np.shape(v), float(k in names)) for k, v in fn3.js.init().items()}; P["lift"][len(g.C.classes):] = 0; return g.flat(P) > 0
def step(g, P, X, on, chains, guide, ridge=.3, damp=.1, h=1e-4, seed=0, old=False, blocks=16):
    K, n = g.K, len(X); o = g.ev(P, X); e = o["E"]; W = 1 / (1 + guide * o["g2"]); W /= W.mean(); E = (W * e).mean()
    u = np.random.default_rng(seed).normal(size=X.shape); u /= np.sqrt((u * u).sum((1, 2)))[:, None, None]; mv = masks(g, MOVES)[on]
    O, O1, O2 = (g.derivs(P, Y)[:, on] for Y in (X, X + h * u, X - h * u)); a, b = g.ev(P, X + h * u), g.ev(P, X - h * u); r1, r2 = (q["sign"] * o["sign"] * np.exp(q["val"] - o["val"]) for q in (a, b))
    m = (W[:, None] * O).mean(0); O, O1, O2 = O - m, O1 - m, O2 - m; F = O * (W * (e - E))[:, None]; f = F.mean(0); F = F.reshape(chains, -1, F.shape[1]).mean(1); S = (O * W[:, None]).T @ O / n
    R = (O1 - O2) / (2 * h); Q = (r1[:, None] * O1 - r2[:, None] * O2) / (2 * h); both = mv[:, None] & mv; big = (R * R).sum(1) * W; R = R * (big < np.quantile(big, .999))[:, None]; G = []
    for i in np.array_split(np.arange(n), blocks):
        w = W[i][:, None]; A = K * g.H * (R[i] * w).T @ R[i] / len(i); B = K * g.H * (Q[i] * w).T @ Q[i] / len(i) + (O[i] * w * (o["V"][i] - E)[:, None]).T @ O[i] / len(i); G.append(A if old else np.where(both, B, A))
    G = np.array(G); A = G.mean(0) + damp * K * S; d = np.sqrt(np.abs(np.diag(A))) + 1e-12; l, V = np.linalg.eigh(A / d[:, None] / d); z = V / d[:, None]; q = np.einsum("ia,bij,ja->ba", z, G, z); err = q.std(0) / np.sqrt(blocks - 1)
    y = V.T @ (f / d); sy = (F / d @ V).std(0) / np.sqrt(chains); dt = -V @ (y / (np.maximum(l, 0) + ridge + 2 * err) * np.maximum(0, 1 - (sy / y)**2)) / d
    # length of the step: the energy of longer and shorter steps on the same samples, reweighted; the longest one within an error of the best wins only if it is the best
    w = W.reshape(chains, -1); mean = lambda w, e: (w * e.reshape(chains, -1)).sum(1) / w.sum(); th = g.flat(P); e0 = np.clip(e, *(lim := np.quantile(e, [.0002, .9998]))); b0 = mean(w, e0).sum(); best = (0., 0., 0., 1.)
    for t in (.15, .3, .6, 1.):
        z = th.copy(); z[on] += t * dt; q = g.ev(g.unflat(z), X); v = 2 * (q["val"] - o["val"]); v = w * np.exp(v - v.max()).reshape(chains, -1); eq = np.clip(q["E"], *lim); c = (v * (eq - b0).reshape(chains, -1)).sum(1) / v.sum() - (w * (e0 - b0).reshape(chains, -1)).sum(1) / w.sum(); ess = v.sum()**2 / (v**2 / w).sum() / w.sum()
        if ess > .4 and c.sum() < best[1]: best = (t, c.sum(), c.std() * np.sqrt(chains), ess)
    c = (w * e.reshape(chains, -1)).mean(1) / w.mean(1); return dt, best, f @ dt, (c.mean(), c.std() / np.sqrt(chains), np.sqrt((W * (e - E)**2).mean()))
def run(g, P, names, its, x, tau, seed, draws=32, thin=4, ridge=.3, damp=.1, old=False, save=None):
    on = masks(g, names); th = g.flat(P); keep = []; hist = []; t0 = time.time(); guide = 1 / (2 * np.median(g.ev(P, x)["g2"])); g.sample(P, x[:1], 0, 1, 1, 1, tau)
    for it in range(its):
        P = g.unflat(th); xs, a = g.sample(P, x, seed + it, 8, draws, thin, tau, guide=guide); x = xs[:, -1]; dt, (t, d, sd, ess), gain, s = step(g, P, xs.reshape(-1, g.N, 3), on, len(xs), guide, ridge, damp, seed=seed + it, old=old); hist.append(s)
        if it >= its / 2: keep.append(th)
        print(f"it {it+1:3d} E {s[0]:9.1f} +- {s[1]:.1f} sd {s[2]:.0f} step {t:.2f} of forecast {gain:.1f}: {d:.1f} +- {sd:.1f}, effective samples {ess:.2f} acc {a[0]:.2f} [{time.time() - t0:.0f}s]", flush=True)
        th = th.copy(); th[on] += t * dt
        if save: save(g.unflat(np.mean(keep, 0) if keep else th), x, np.array(hist))
    return g.unflat(np.mean(keep, 0) if keep else th), x, np.array(hist)
if __name__ == "__main__":
    a, out, N, rs, its, tau, terms, draws = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]), sys.argv[7].split(), int(sys.argv[8])
    g = fn3.Gas(N, rs); P, x0 = fn3.load(a, "x"); P["orb"] = P["orb"] * ("orb" in terms); old = os.environ.get("OLD") == "1"; P, x, h = run(g, P, terms, its, x0, tau, 4242, draws, old=old, save=lambda P, x, h: np.savez(out, x=x, hist=h, **P)); np.savez(out, x=x, hist=h, **P)
    xs, a = g.sample(P, x, 777, 40, 160, 10, tau); o = g.ev(P, xs); print("fresh E %.2f +- %.2f" % vmc3.mean_se(o["E"]), "sd %.0f acc %.2f rhat %.4f" % (o["E"].std(), a[0], vmc3.rhat(o["E"])))
