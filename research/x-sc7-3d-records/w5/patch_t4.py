
s = open('train3.py').read()
s = s.replace('python train3.py', 'SVD-truncated SR with correlated reweighting line search (checkpoint 5).\npython train4.py')
s = s.replace('lp_one = lambda', '''NAMES = []
for (path_, leaf_) in jax.tree_util.tree_flatten_with_path({k: jnp.asarray(v, float) for k, v in P0.items()})[0]: NAMES += [str(path_[0].key)] * int(np.size(leaf_))
NAMES = np.array(NAMES)
CUT = float(os.environ.get("CUT", 1e-3)); LSCALES = [float(v) for v in os.environ.get("LSCALES", "0.25 0.5 1").split()]
lp_one = lambda''', 1)
a = s.index('    A = G + damp * K * S; dd')
b = s.index('    return dt, q, E')
s = s[:a] + '''    act = (MASK > 0) & (NAMES != "fs") & np.isfinite(sc) & (sc < np.inf)
    S = np.where(np.isfinite(S), S, 0.); G = np.where(np.isfinite(G), G, 0.); f = np.where(np.isfinite(f), f, 0.)
    S = np.where(act[:, None] & act[None, :], S, 0.); G = np.where(act[:, None] & act[None, :], G, 0.); f = np.where(act, f, 0.)
    A = G + damp * K * S
    lS, QS = np.linalg.eigh(S)
    keepS = lS >= CUT * lS.max()
    Qk = QS[:, keepS]
    Ar = Qk.T @ A @ Qk; fr = Qk.T @ f
    l, Q = np.linalg.eigh(Ar); y = Q.T @ fr
    inv = np.where(l > 1e-10 * max(l.max(), 1e-300), 1 / np.maximum(l, 1e-300), 0.)
    dts = -(Qk @ (Q @ (y * inv)))
    dt = dts / sc
    dt = np.where(np.isfinite(dt) & act, dt, 0.)
    q = float(np.sqrt(max(dts @ S @ dts, 0)))
    SRINFO.update(nkeep=int(keepS.sum()), nact=int(act.sum()))
''' + s[b:]
s = s.replace('def sr_step(', 'SRINFO = {}\ndef sr_step(', 1)
# line search replaces the update
old = s[s.index('    rr = rate * min(1, capstep'):s.index('    c = E.reshape(chains, -1).mean(1)')]
s = s.replace(old, '''    dt = dt * rate
    lp0 = np.asarray(LP_b(th, X)); E0 = float(E.mean()); se0 = float(E.reshape(chains, -1).mean(1).std(ddof=1) / np.sqrt(chains))
    best = (0.0, E0, 1.0); trials = []
    for al in sorted(LSCALES, reverse=True):
        th2 = th + al * jnp.asarray(dt)
        E2, _ = E_b(th2, X); E2 = np.asarray(E2); lp2 = np.asarray(LP_b(th2, X))
        lw = 2 * (lp2 - lp0); lw = lw - lw.max(); w = np.exp(lw); w = np.where(np.isfinite(w), w, 0.)
        ess = w.sum()**2 / (len(w) * (w * w).sum() + 1e-300)
        Er = float((w * E2).sum() / w.sum()) if np.isfinite(E2).all() else np.inf
        trials.append((al, round(Er, 1), round(float(ess), 3)))
        if ess > 0.5 and Er < best[1] - 0.25 * se0:
            best = (al, Er, ess); break
    rr = best[0]
''')
s = s.replace('th = th + rr * jnp.asarray(dt)', 'th = th + rr * jnp.asarray(dt)\n    dt = dt  ')
s = s.replace('maxp {mx:.3g} [', 'maxp {mx:.3g} kept {SRINFO.get("nkeep")}/{SRINFO.get("nact")} ls {trials} [')
# init fv/ft
s = s.replace('''    else: Pi = {k: np.asarray(v, float) for k, v in P0.items()}''', '''    else: Pi = {k: np.asarray(v, float) for k, v in P0.items()}
    THREEINIT = float(os.environ.get("THREEINIT", 0))
    if THREEINIT:
        for kk in ("fv", "ft"):
            if not np.any(Pi[kk]): Pi[kk] = THREEINIT * np.random.default_rng(7).choice([-1., 1.], np.shape(Pi[kk])) * (1 + 0.5 * np.random.default_rng(8).random(np.shape(Pi[kk])))''')
s = s.replace('" f0 fs fv ft"', '" f0 fv ft"')
open('train4.py','w').write(s)
print('ok')
