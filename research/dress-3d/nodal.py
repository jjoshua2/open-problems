"""Newton steps for the front state with the right curvature for the parameters that move its zeros.

A change delta multiplies psi by 1 + delta . O, O = d log psi / d theta, and moves the energy by 2 f . delta + delta G delta.  For parameters of the positive factor
G = K <grad O . grad O>.  Next to a zero, a parameter that moves the zero has O ~ 1 / distance; the integration by parts behind that form then leaves out a surface term, and the
form is much too large: it holds the zeros still.  Between two such parameters this uses the energy itself,
G = K <grad(psi O) . grad(psi O) / psi^2> + <(V - E) O O>,   with the smooth product psi O differentiated along one random direction per sample.
Samples come from psi^2 (1 + guide |grad log psi|^2) and carry weights, because E_L and O both diverge at the zeros.

python nodal.py in.npz out.npz electrons rs iterations tau "terms" draws      env OLD=1 keeps the old curvature, for comparison"""
import os, sys, time, numpy as np, fn3, opt3, vmc3
MOVES = ("h", "orb", "flow")   # parameters that move the zeros
def step(g, P, X, on, chains, guide, damp=.1, h=1e-4, seed=0, old=False, blocks=16):
    K, n = g.K, len(X); o = g.ev(P, X); e = o["E"]; W = 1 / (1 + guide * o["g2"]); W /= W.mean(); E = (W * e).mean()
    u = np.random.default_rng(seed).normal(size=X.shape); u /= np.sqrt((u * u).sum((1, 2)))[:, None, None]; mv = opt3.masks(g, MOVES)[on]
    O, O1, O2 = (g.derivs(P, Y)[:, on] for Y in (X, X + h * u, X - h * u)); a, b = g.ev(P, X + h * u), g.ev(P, X - h * u); r1, r2 = (q["sign"] * o["sign"] * np.exp(q["val"] - o["val"]) for q in (a, b))
    m = (W[:, None] * O).mean(0); O, O1, O2 = O - m, O1 - m, O2 - m; F = O * (W * (e - E))[:, None]; f = F.mean(0); F = F.reshape(chains, -1, F.shape[1]).mean(1); S = (O * W[:, None]).T @ O / n
    R = (O1 - O2) / (2 * h); Q = (r1[:, None] * O1 - r2[:, None] * O2) / (2 * h); both = mv[:, None] & mv; big = (R * R).sum(1) * W; R = R * (big < np.quantile(big, .999))[:, None]; G = []
    for i in np.array_split(np.arange(n), blocks):
        w = W[i][:, None]; A = K * g.H * (R[i] * w).T @ R[i] / len(i); B = K * g.H * (Q[i] * w).T @ Q[i] / len(i) + (O[i] * w * (o["V"][i] - E)[:, None]).T @ O[i] / len(i); G.append(A if old else np.where(both, B, A))
    G = np.array(G); A = G.mean(0) + damp * K * S; d = np.sqrt(np.abs(np.diag(A))) + 1e-12; l, V = np.linalg.eigh(A / d[:, None] / d); z = V / d[:, None]; q = np.einsum("ia,bij,ja->ba", z, G, z); err = q.std(0) / np.sqrt(blocks - 1)
    y = V.T @ (f / d); sy = (F / d @ V).std(0) / np.sqrt(chains); dt = -V @ (y / (np.maximum(np.abs(l), 1e-7) + 2 * err) * np.maximum(0, 1 - (sy / y)**2)) / d
    c = (W * e).reshape(chains, -1).mean(1) / W.reshape(chains, -1).mean(1); return dt, max(np.sqrt(dt @ S @ dt), np.quantile(np.abs(O @ dt) / np.sqrt(1 + guide * o["g2"]), .999) / 4), f @ dt, (c.mean(), c.std() / np.sqrt(chains), np.sqrt((W * (e - E)**2).mean())), l, np.sqrt(np.diag(G.mean(0))[mv].clip(0) / np.maximum(np.diag(np.mean([K * g.H * (R * W[:, None]).T @ R / n], 0))[mv], 1e-30))
def run(g, P, names, its, x, tau, seed, draws=32, thin=5, rate=.7, damp=.1, cap=.3, old=False, save=None):
    on = opt3.masks(g, names); th = g.flat(P); keep = []; hist = []; t0 = time.time(); guide = 1 / (2 * np.median(g.ev(P, x)["g2"])); g.sample(P, x[:1], 0, 1, 1, 1, tau)
    for it in range(its):
        P = g.unflat(th); xs, a = g.sample(P, x, seed + it, 8, draws, thin, tau, guide=guide); x = xs[:, -1]; dt, q, gain, s, l, ratio = step(g, P, xs.reshape(-1, g.N, 3), on, len(xs), guide, damp, seed=seed + it, old=old); hist.append(s)
        if it >= its / 2: keep.append(th)
        if it % max(1, its // 8) == 0 or it == its - 1: print(f"it {it+1:3d} E {s[0]:9.1f} +- {s[1]:.1f} sd {s[2]:.0f} step {q:.3f} forecast {gain:.1f} acc {a[0]:.2f} lowest {l[:3].round(5)} [{time.time() - t0:.0f}s]", flush=True)
        th = th.copy(); th[on] += rate * min(1, cap / q) * dt
        if save: save(g.unflat(np.mean(keep, 0) if keep else th), x, np.array(hist))
    if its: print("size of the new curvature against the old, square root, by zero-moving parameter:", ratio.round(2))
    return g.unflat(np.mean(keep, 0) if keep else th), x, np.array(hist)
if __name__ == "__main__":
    a, out, N, rs, its, tau, terms, draws = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]), sys.argv[7].split(), int(sys.argv[8])
    g = fn3.Gas(N, rs); z = np.load(a); P = {k: z[k] for k in fn3.KEYS}; old = os.environ.get("OLD") == "1"; P, x, h = run(g, P, terms, its, z["x"], tau, 4242, draws, old=old, save=lambda P, x, h: np.savez(out, x=x, hist=h, **P)); np.savez(out, x=x, hist=h, **P)
    xs, a = g.sample(P, x, 777, 40, 160, 10, tau); o = g.ev(P, xs); print("fresh E %.2f +- %.2f" % vmc3.mean_se(o["E"]), "sd %.0f acc %.2f rhat %.4f" % (o["E"].std(), a[0], vmc3.rhat(o["E"])))
