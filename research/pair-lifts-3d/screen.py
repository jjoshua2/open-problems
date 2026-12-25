"""Which new terms would lower the energy?  Forecast from samples of a finished state, without training anything.

Every candidate is a set of functions O of the positions that a new term would add to log psi for small coefficients.  With all stored parameters free as well, the energy moves by
2 f . delta + delta G delta (newton.py).  delta is solved on one half of the chains and its energy evaluated on the other half, so that noise can't pass for a gain.

python screen.py state.npz electrons rs tau draws"""
import os, sys, time
os.environ.setdefault("XLA_FLAGS", "--xla_cpu_multi_thread_eigen=false")
import numpy as np, jax, jax.numpy as jnp, fn3, newton, jstate3 as js
a, N, rs, tau, draws = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
g = fn3.Gas(N, rs); C = g.C; P, x0 = fn3.load(a, "x"); U, k = C.U, C.k; off = 1 - np.eye(N); ch = jnp.asarray(np.stack([C.same, C.anti], -1)); PW, FW = jnp.asarray(js.PW), jnp.asarray(js.FW); BW = jnp.array([.68, 1.35])
def moved(x):
    """periodic separation vectors, tau, moved positions of the stored state"""
    d = x[:, None] - x[None]; sn, v = jnp.sin(k * d), 1 - jnp.cos(k * d); s = sn * (1 + v / 3 + 2 * v * v / 15) / k; t = ((v + v**2 / 6 + 2 * v**3 / 45) / k**2).sum(-1)
    gw = jnp.exp(-t[..., None] / PW**2); h = jnp.einsum("wc,ijc,ijw->ij", P["h"], ch, gw); fl = P["flow"][0] * (C.same - C.anti) + P["flow"][1] * off; return s, t, x + ((h * off)[..., None] * s + (k * fl)[..., None] * sn).sum(1)
def logdet(y): ph = lambda z: jnp.exp(1j * k * z @ C.occupied.T); return jnp.linalg.slogdet(ph(y[:U]))[1] + jnp.linalg.slogdet(ph(y[U:]))[1] + jnp.log(jnp.abs(1 + js.lift_sum(C, P["lift"], y)))
NL = 6
def lag(t): q = 2 * t[..., None] / 1.2**2; return q**jnp.arange(NL) * jnp.exp(-q / 2) / jnp.array([1., 1, 4, 27, 256, 3125])  # ripples in the pair distance
def extra(x):
    """candidates for the positive factor (functions) and for the moved positions (functions, electron, axis)"""
    s, t, y = moved(x); L = lag(t) * off[..., None]; w = jnp.exp(-t[..., None] / BW**2) * off[..., None]; n = jnp.einsum("ijw,ijc->iwc", w, ch); v = jnp.einsum("ijw,ijc,ija->iwca", w, ch, s); W = v.reshape(N, 4, 3); D = n.reshape(N, 4); iu = np.triu_indices(4)
    pos = dict(pair_ripples=jnp.einsum("ijn,ijc->nc", L, ch).ravel() / 2, density_products=(D[:, iu[0]] * D[:, iu[1]]).sum(0), density_cubes=jnp.einsum("ia,ib,ib->ab", D, D, D).ravel(), vector_density=jnp.einsum("iax,iax,ib->ab", W, W, D).ravel(), neighbour_vectors=jnp.einsum("ijw,ijc,iax,jax->wca", w, ch, W, W).ravel(), neighbour_density=jnp.einsum("ijw,ijc,ia,ja->wca", w, ch, D, D).ravel())
    mv = dict(backflow_ripples=jnp.einsum("ijn,ijc,ijx->ncix", L, ch, s).reshape(-1, N, 3), backflow_own_density=jnp.einsum("iax,ib->abix", W, D).reshape(-1, N, 3), backflow_neighbour_density=jnp.einsum("ijw,ijc,ijx,ja->wcaix", w, ch, s, D).reshape(-1, N, 3), backflow_of_backflow=jnp.einsum("ijw,ijc,jax->wcaix", w, ch, W).reshape(-1, N, 3), backflow_along_bond=jnp.einsum("ijw,ijc,ijx,ijy,jay->wcaix", w, ch, s, s, W).reshape(-1, N, 3), backflow_own_along_bond=jnp.einsum("ijw,ijc,ijx,ijy,iay->wcaix", w, ch, s, s, W).reshape(-1, N, 3))
    return pos, mv, y
TW = jnp.array([.68, .95, 1.35, 1.9, 2.7]); occ, empty = C.occupied, C.empty; near_ = {tuple(w): i for i, w in enumerate(empty)}; n2 = lambda w: int((np.asarray(w)**2).sum()); like, keys = [], []
for a in range(U):
    for b in range(a):
        for A, e_ in enumerate(empty):
            B = near_.get(tuple(occ[a] + occ[b] - e_))
            if B is not None and B < A and n2(e_) + n2(empty[B]) - n2(occ[a]) - n2(occ[b]) <= int(os.environ.get("REACH", 6)): one = sorted([(n2(occ[a]), n2(occ[b]))[::-1], (n2(e_), n2(empty[B]))[::-1]]); like.append((a, b, A, B)); keys.append((*one[0], *one[1], *sorted((n2(e_ - occ[a]), n2(e_ - occ[b])))))
like = np.array(like); ks = sorted(set(keys)); at = {q: i for i, q in enumerate(ks)}; lc = np.array([at[q] for q in keys]); same = [np.triu(np.ones((U, U)), 1)] * 2
def bracket(x):
    """more terms next to the determinants, for pairs of electrons with the bare separation e: both derivatives of the determinants on one electron each (together), or both on the same
    electron (own), for unlike and like spins; and lifts of two electrons of the same spin.  form: isotropic and along the line"""
    s, t, y = moved(x); R, G, H = [], [], []
    for z in (y[:U], y[U:]): A = jnp.exp(1j * k * z @ occ.T); B = jnp.linalg.inv(A); R.append(B @ jnp.exp(1j * k * z @ empty.T)); G.append(jnp.einsum("iq,qa,qj->iaj", A, 1j * k * occ, B)); H.append(-jnp.einsum("iq,qa,qb,qi->iab", A, k * occ, k * occ, B).real)
    S = 1 / (1 + js.lift_sum(C, P["lift"], y)); own_ = [jnp.einsum("iai->ia", q).real for q in G]; tr = [jnp.einsum("iaa->i", q) for q in H]; out = {}
    def form(flat, along, e, tt, w): g_ = jnp.exp(-tt[..., None] / TW**2) * w[..., None]; u2 = (e * e).sum(-1); return jnp.concatenate([jnp.einsum("ij,ijw->w", flat, g_), jnp.einsum("ij,ijw->w", along - u2 * flat / 3, g_)]) * S
    e, tt = s[:U, U:], t[:U, U:]; out["pairs_together"] = form(own_[0] @ own_[1].T, jnp.einsum("ija,ia->ij", e, own_[0]) * jnp.einsum("ija,ja->ij", e, own_[1]), e, tt, jnp.ones((U, U))); out["pairs_own"] = form(tr[0][:, None] + tr[1], jnp.einsum("ija,ijb,iab->ij", e, e, H[0]) + jnp.einsum("ija,ijb,jab->ij", e, e, H[1]), e, tt, jnp.ones((U, U))); lt, lo = 0, 0
    for q in (0, 1):
        e, tt = s[q * U:(q + 1) * U, q * U:(q + 1) * U], t[q * U:(q + 1) * U, q * U:(q + 1) * U]; D = jnp.einsum("ia,jb->iajb", own_[q], own_[q]) - jnp.einsum("iaj,jbi->iajb", G[q], G[q]).real; w = jnp.triu(jnp.ones((U, U)), 1); lt += form(jnp.einsum("iaja->ij", D), jnp.einsum("ija,ijb,iajb->ij", e, e, D), e, tt, w); lo += form(tr[q][:, None] + tr[q], jnp.einsum("ija,ijb,iab->ij", e, e, H[q]) + jnp.einsum("ija,ijb,jab->ij", e, e, H[q]), e, tt, w)
    a, b, A, B = like.T; return {**out, "pairs_like_together": lt, "pairs_like_own": lo, "lifts_like": sum(jax.ops.segment_sum((q[a, A] * q[b, B] - q[a, B] * q[b, A]).real, lc, len(ks)) for q in R) * S}
def feats(x): pos, mv, y = extra(x); G = jax.grad(logdet)(y); return {**pos, **{q: jnp.einsum("nix,ix->n", b, G) for q, b in mv.items()}, **bracket(x)}
F = jax.jit(jax.vmap(feats)); ev = lambda X: (lambda r: {q: np.concatenate([np.asarray(o[q]) for o in r]) for q in r[0]})([F(X[i:i + 1024]) for i in range(0, len(X), 1024)])
guide = 1 / (2 * np.median(g.ev(P, x0)["g2"])); t0 = time.time(); xs, acc = g.sample(P, x0, 99, 20, draws, 6, tau, guide=guide); M = len(xs); X = xs.reshape(-1, N, 3); n = len(X)
u = np.random.default_rng(5).normal(size=X.shape); u /= np.sqrt((u * u).sum((1, 2)))[:, None, None]; h = 1e-4; on = newton.masks(g, "u h p ps fv ft flow lift".split()); o, A, B = g.ev(P, X), g.ev(P, X + h * u), g.ev(P, X - h * u); new = [ev(Y) for Y in (X, X + h * u, X - h * u)]; old = [g.derivs(P, Y)[:, on] for Y in (X, X + h * u, X - h * u)]
sets = {q: v.shape[1] for q, v in new[0].items()}; O, O1, O2 = (np.concatenate([a, *b.values()], 1) for a, b in zip(old, new)); sc = O.std(0) + 1e-300; O, O1, O2 = O / sc, O1 / sc, O2 / sc; moves = np.concatenate([newton.masks(g, newton.MOVES)[on]] + [np.full(m, q.startswith(("backflow", "pairs", "lifts"))) for q, m in sets.items()])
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
group = {"all positive": [q for q in sets if not q.startswith(("backflow", "pairs", "lifts"))], "all backflow": [q for q in sets if q.startswith("backflow")], "pairs, unlike": ["pairs_together", "pairs_own"], "pairs, all": [q for q in sets if q.startswith("pairs")], "pairs and backflow": [q for q in sets if q.startswith(("pairs", "backflow"))], "everything": list(sets)}
for t in ["stored", *sets, *group]:
    ix = np.flatnonzero(stored | np.isin(names, group.get(t, [t]))); print(f"{t:27s} {len(ix):4d} functions, ridge 1e-2 to 1:", "   ".join("%7.1f +- %4.1f" % gain(ix, q) for q in (.01, .03, .1, .3, 1.)), flush=True)
