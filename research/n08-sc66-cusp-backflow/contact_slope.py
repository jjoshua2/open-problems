from common import *
# Forced like-spin contact probe, both electrons moved symmetrically about the pair centre, both directions
# averaged (removes smooth odd terms), Richardson extrapolation in R. Same method as true_cusp.py (O-11).
def probe(apply, params, L, X, pairs, h):
    apply = jax.jit(apply)
    radii = h * np.array([1., 2., 4., 8.])
    ang = np.pi * (0.031 + np.arange(3) / 3)
    # 3D directions: use several directions on sphere
    dirs = []
    for a in ang:
        for b in ang:
            dirs.append([np.sin(a) * np.cos(b), np.sin(a) * np.sin(b), np.cos(a)])
    dirs = np.array(dirs); dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    res = []
    for x in X:
        r0 = x.reshape(N, 3)
        pts = []; meta = []
        for (i, j) in pairs:
            d = r0[j] - r0[i]; d -= L * np.round(d / L)
            c = r0[i] + d / 2
            for u in dirs:
                for R in radii:
                    for sgn in (-1., 1.):
                        y = r0.copy()
                        y[i] = (c + sgn * R / 2 * u) % L
                        y[j] = (c - sgn * R / 2 * u) % L
                        pts.append(y.ravel())
        pts = np.array(pts)
        l = np.concatenate([np.asarray(apply(params, pts[k:k + 512])[1]) for k in range(0, len(pts), 512)]
        )
        z = l.reshape(len(pairs), len(dirs), 4, 2)
        f = z.mean(-1) - np.log(radii)[None, None, :]     # like spins: ell = 1
        m = np.diff(f, axis=-1) / np.diff(radii)[None, None, :]
        slope = 2 * m[..., :-1] - m[..., 1:]
        res.append(slope[..., 0].ravel())
    return np.concatenate(res)
if __name__ == "__main__":
    out = {}
    rng = np.random.default_rng(11)
    like = [(a, b) for a in range(0, 33, 4) for b in (a + 1, a + 2)] + [(a, b) for a in range(33, 64, 4) for b in (a + 1, a + 2)]
    for rs in (int(sys.argv[1]),):
        apply, p, L = load_state(rs)
        q = project(p, L)
        X = np.load("states/rs1_configs.npz")["x"][:6] if rs == 1 else rng.uniform(0, L, (6, N * 3))
        h = 1e-4 * max(1., rs / 5)
        res = {"configs": "stored entry configs" if rs == 1 else "uniform random (not equilibrated)", "h": h}
        for name, pp in (("base", p), ("proj", q)):
            s = probe(apply, pp, L, X, like, h)
            res[name] = dict(n=len(s), median=float(np.median(s)), q10=float(np.quantile(s, .1)), q90=float(np.quantile(s, .9)),
                             median_abs_err=float(np.median(np.abs(s - .25))), frac_negative=float(np.mean(s < 0)))
        out[rs] = res
        print(rs, json.dumps(res, indent=1), flush=True)
    json.dump(out, open(f"results_contact_slope_rs{rs}.json", "w"), indent=1)
