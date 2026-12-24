"""Which new terms would lower the energy?  Forecast from samples of a finished state, without training anything.

Every candidate is a set of functions O of the positions that a new term would add to log psi for small coefficients.  With all stored parameters free as well, the energy moves by
2 f . delta + delta G delta (nodal.py).  delta is solved on one half of the chains and its energy evaluated on the other half, so that noise can't pass for a gain.

python screen.py state.npz electrons rs tau draws"""
import os, sys, time
os.environ.setdefault("XLA_FLAGS", "--xla_cpu_multi_thread_eigen=false")
import numpy as np, jax, jax.numpy as jnp, fn3, opt3, nodal, jstate3 as js
a, N, rs, tau, draws = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
g = fn3.Gas(N, rs); C = g.C; z = np.load(a); P = {k: z[k] for k in fn3.KEYS}; U, k = C.U, C.k; off = 1 - np.eye(N); ch = jnp.asarray(np.stack([C.same, C.anti], -1)); PW, FW = jnp.asarray(js.PW), jnp.asarray(js.FW); BW = jnp.array([.68, 1.35])
def moved(x):
    """periodic separation vectors, tau, moved positions of the stored state"""
    d = x[:, None] - x[None]; sn, v = jnp.sin(k * d), 1 - jnp.cos(k * d); s = sn * (1 + v / 3 + 2 * v * v / 15) / k; t = ((v + v**2 / 6 + 2 * v**3 / 45) / k**2).sum(-1)
    gw = jnp.exp(-t[..., None] / PW**2); h = jnp.einsum("wc,ijc,ijw->ij", P["h"], ch, gw); fl = P["flow"][0] * (C.same - C.anti) + P["flow"][1] * off; return s, t, x + ((h * off)[..., None] * s + (k * fl)[..., None] * sn).sum(1)
wt = np.concatenate([np.ones(1), 2 * np.ones(len(C.occ)), 2 * np.asarray(P["orb"])[C.pi]])
def logdet(y): th = y @ C.orb.T; co, si = jnp.cos(th), jnp.sin(th); return jnp.linalg.slogdet((co[:U] * wt) @ co[U:].T + (si[:U] * wt) @ si[U:].T)[1]
NL = 6
def lag(t): q = 2 * t[..., None] / 1.2**2; return q**jnp.arange(NL) * jnp.exp(-q / 2) / jnp.array([1., 1, 4, 27, 256, 3125])  # ripples in the pair distance
def extra(x):
    """candidates for the positive factor (functions) and for the moved positions (functions, electron, axis)"""
    s, t, y = moved(x); L = lag(t) * off[..., None]; w = jnp.exp(-t[..., None] / BW**2) * off[..., None]; n = jnp.einsum("ijw,ijc->iwc", w, ch); v = jnp.einsum("ijw,ijc,ija->iwca", w, ch, s); W = v.reshape(N, 4, 3); D = n.reshape(N, 4); iu = np.triu_indices(4)
    pos = dict(pair_ripples=jnp.einsum("ijn,ijc->nc", L, ch).ravel() / 2, density_products=(D[:, iu[0]] * D[:, iu[1]]).sum(0), density_cubes=jnp.einsum("ia,ib,ib->ab", D, D, D).ravel(), vector_density=jnp.einsum("iax,iax,ib->ab", W, W, D).ravel(), neighbour_vectors=jnp.einsum("ijw,ijc,iax,jax->wca", w, ch, W, W).ravel(), neighbour_density=jnp.einsum("ijw,ijc,ia,ja->wca", w, ch, D, D).ravel())
    mv = dict(backflow_ripples=jnp.einsum("ijn,ijc,ijx->ncix", L, ch, s).reshape(-1, N, 3), backflow_own_density=jnp.einsum("iax,ib->abix", W, D).reshape(-1, N, 3), backflow_neighbour_density=jnp.einsum("ijw,ijc,ijx,ja->wcaix", w, ch, s, D).reshape(-1, N, 3), backflow_of_backflow=jnp.einsum("ijw,ijc,jax->wcaix", w, ch, W).reshape(-1, N, 3), backflow_along_bond=jnp.einsum("ijw,ijc,ijx,ijy,jay->wcaix", w, ch, s, s, W).reshape(-1, N, 3), backflow_own_along_bond=jnp.einsum("ijw,ijc,ijx,ijy,iay->wcaix", w, ch, s, s, W).reshape(-1, N, 3))
    return pos, mv, y
qs = C.orb; q2 = np.rint((qs**2).sum(1) / k**2).astype(int); SQ = jnp.asarray((q2[:, None] == np.unique(q2)) * 1.); more = js.waves(12); mm = (more**2).sum(1); more, mm = more[mm > q2.max()], mm[mm > q2.max()]; SM = jnp.asarray((mm[:, None] == np.unique(mm)) * 1.)
def orbitals(c, x):
    """log of the determinant with changes to its orbitals: shifts and amplitudes that depend on the shell of the wave, a pair function of its own, more shells"""
    s, t, y = moved(x); w = jnp.exp(-t[..., None] / BW**2) * off[..., None]; D = jnp.einsum("ijw,ijc->iwc", w, ch).reshape(N, 4); W = jnp.einsum("ijw,ijc,ija->iwca", w, ch, s).reshape(N, 4, 3)
    th = y @ qs.T + jnp.einsum("iax,qx,qs,sa->iq", W, qs, SQ, c["shift_by_shell"]); am = 1 + jnp.einsum("ia,qs,sa->iq", D, SQ, c["amplitude_by_shell"]) + jnp.einsum("iax,qx,qs,sa->iq", W, qs, SQ, 0 * c["shift_by_shell"]); co, si = jnp.cos(th) * am, jnp.sin(th) * am; M = (co[:U] * wt) @ co[U:].T + (si[:U] * wt) @ si[U:].T
    e = y[:U, None] - y[None, U:]; v = 1 - jnp.cos(k * e); tt = ((v + v**2 / 6 + 2 * v**3 / 45) / k**2).sum(-1); M += jnp.einsum("w,ijw->ij", c["pair_function"], jnp.exp(-tt[..., None] / PW**2)); return jnp.linalg.slogdet(M + jnp.cos(e @ (k * more).T) @ (SM @ c["more_shells"]))[1]
zero = dict(shift_by_shell=jnp.zeros((SQ.shape[1], 4)), amplitude_by_shell=jnp.zeros((SQ.shape[1], 4)), pair_function=jnp.zeros(7), more_shells=jnp.zeros(SM.shape[1]))
def feats(x): pos, mv, y = extra(x); G = jax.grad(logdet)(y); return {**pos, **{q: jnp.einsum("nix,ix->n", b, G) for q, b in mv.items()}, **{"zeros_" + q: v.ravel() for q, v in jax.grad(orbitals)(zero, x).items()}}
F = jax.jit(jax.vmap(feats)); ev = lambda X: (lambda r: {q: np.concatenate([np.asarray(o[q]) for o in r]) for q in r[0]})([F(X[i:i + 1024]) for i in range(0, len(X), 1024)])
guide = 1 / (2 * np.median(g.ev(P, z["x"])["g2"])); t0 = time.time(); xs, acc = g.sample(P, z["x"], 99, 20, draws, 6, tau, guide=guide); M = len(xs); X = xs.reshape(-1, N, 3); n = len(X)
u = np.random.default_rng(5).normal(size=X.shape); u /= np.sqrt((u * u).sum((1, 2)))[:, None, None]; h = 1e-4; on = opt3.masks(g, "u h p ps fv ft orb flow".split()); o, A, B = g.ev(P, X), g.ev(P, X + h * u), g.ev(P, X - h * u); new = [ev(Y) for Y in (X, X + h * u, X - h * u)]; old = [g.derivs(P, Y)[:, on] for Y in (X, X + h * u, X - h * u)]
sets = {q: v.shape[1] for q, v in new[0].items()}; O, O1, O2 = (np.concatenate([a, *b.values()], 1) for a, b in zip(old, new)); sc = O.std(0) + 1e-300; O, O1, O2 = O / sc, O1 / sc, O2 / sc; moves = np.concatenate([opt3.masks(g, nodal.MOVES)[on]] + [np.full(m, q.startswith(("backflow", "zeros"))) for q, m in sets.items()])
print(f"{n} samples in {time.time() - t0:.0f}s, acceptance {acc[0]:.2f}, functions {sets}", flush=True)
W = 1 / (1 + guide * o["g2"]); W /= W.mean(); E = (W * o["E"]).mean(); m = (W[:, None] * O).mean(0); O, O1, O2 = O - m, O1 - m, O2 - m; r1, r2 = (q["sign"] * o["sign"] * np.exp(q["val"] - o["val"]) for q in (A, B)); R = (O1 - O2) / (2 * h); Q = (r1[:, None] * O1 - r2[:, None] * O2) / (2 * h); lim = np.quantile(np.abs(R), .9999, axis=0); R = np.clip(R, -lim, lim)
K, both = g.K, moves[:, None] & moves; fold = np.repeat(np.arange(M) % 8, draws); f, G, S = [], [], []
for i in range(8):
    j = fold == i; w = W[j][:, None]; nj = j.sum(); f.append((O[j] * w * (o["E"][j] - E)[:, None]).sum(0) / nj); G.append(np.where(both, K * g.H * (Q[j] * w).T @ Q[j] + (O[j] * w * (o["V"][j] - E)[:, None]).T @ O[j], K * g.H * (R[j] * w).T @ R[j]) / nj); S.append((O[j] * w).T @ O[j] / nj)
f, G, S = map(np.array, (f, G, S)); names = np.concatenate([np.full(on.sum(), "stored")] + [np.full(m, q) for q, m in sets.items()])
def gain(ix, ridge):
    """each fold in turn is held out; the step comes from the other seven"""
    r = []
    for i in range(8):
        a = np.arange(8) != i; p, q = f[a].mean(0)[ix], (G[a].mean(0) + K * S[a].mean(0))[np.ix_(ix, ix)]; d = np.sqrt(np.abs(np.diag(q))) + 1e-30; l, V = np.linalg.eigh(q / d[:, None] / d); y = V.T @ (p / d); e = -(V @ (y / (np.maximum(l, 0) + ridge))) / d; r.append(2 * f[i][ix] @ e + e @ G[i][np.ix_(ix, ix)] @ e)
    return np.mean(r), np.std(r, ddof=1) / np.sqrt(8)
stored = names == "stored"
for t in ["stored", *sets, "positive", "backflow", "zeros", "everything"]:
    ix = np.flatnonzero(stored | (names == t) | (t == "everything") | ((t == "positive") & ~moves) | (np.char.startswith(names, t) if t in ("backflow", "zeros") else False)); print(f"{t:27s} {len(ix):4d} functions, ridge 1e-4 to 1e-1:", "   ".join("%7.1f +- %4.1f" % gain(ix, q) for q in (1e-4, 1e-3, 1e-2, 1e-1)), flush=True)
if len(sys.argv) > 6: np.savez(sys.argv[6], f=f, G=G, S=S, names=names, sc=sc, moves=moves, K=K)
