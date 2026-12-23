"""Slow, flexible prototype (JAX, every determinant from scratch) to compare ansatz forms on 6x16 with the same training.
psi = J * det(P_up W_up) det(P_dn W_dn)  or  J * det(W_up F W_dn^T), W_s = B_1 D_1[x] ... B_n D_n[x] Phi_s; optional spin-flip sum."""
import os, sys, time, json, argparse, numpy as np
os.environ.setdefault("XLA_FLAGS", "--xla_cpu_multi_thread_eigen=false"); import jax, jax.numpy as jnp; jax.config.update("jax_enable_x64", True)
from jax.flatten_util import ravel_pytree; import scipy.linalg as sl, hubbf as H, pbf, start, mf
ap = argparse.ArgumentParser(); A = ap.add_argument
A("--name", required=True); A("--layers", type=int, default=1); A("--env", type=int, default=0); A("--pair", type=int, default=0); A("--flip", type=int, default=0); A("--steps", type=int, default=30); A("--chains", type=int, default=256); A("--per", type=int, default=4); A("--sweeps", type=int, default=2); A("--lr", type=float, default=0.1); A("--shift", type=float, default=0.03); A("--rb", type=int, default=3); A("--sec", type=float, default=600); A("--init"); A("--quad", type=int, default=0); A("--rh", type=int, default=1); A("--seed", type=int, default=0); a = ap.parse_args()
LX, LY, NU, LAM, REF = 6, 16, 42, 8, 126; geo = pbf.Geo(LX, LY, LAM, a.rh, a.rb); lat = geo.lat; L = lat.L; cl = geo.classes(orbr=6); nb = jnp.asarray(geo.nb); K = geo.K
old, _, _, w0, u0 = start.published(REF); st0, _ = pbf.start(LX, LY, NU, LAM, start.FIT[REF], 0.4, 1.3); Phi0 = [jnp.asarray(p) for p in st0.Phi]; hopA = pbf.hop(lat)
cO, nO = cl["O"]; cJ, nJ = cl["J"]; cB, nBc = cl["B"]; ch, nh = cl["h"]; J0 = np.stack([start.pair_by_distance(lat, w0, old), start.pair_by_distance(lat, u0, old), np.zeros((L, L))]); np.fill_diagonal(J0[0], -0.3)
def tied(M, c, n): s = np.bincount(c.ravel(), M.ravel(), n); return s / np.bincount(c.ravel(), minlength=n)
n = a.layers; X = pbf.expA(hopA, 0.2); Xs = pbf.expA(hopA, 0.4 / n)
th = dict(J=jnp.asarray(tied(J0, cJ, nJ)), O=jnp.zeros(nO), B=[jnp.asarray(tied((X if l == 0 else Xs)[np.arange(L)[:, None], geo.nbB], cB[0], nBc)) for l in range(n)], f=[jnp.array([0.0, 0.0, -1.3 / n]) for l in range(n)], t=jnp.zeros((K // 2 if a.rh == 1 else geo.nb.shape[1], 3, 3)))
F = [("s", "nnq", "nnm", "nnp")]
if a.env: th["e"] = [jnp.zeros((4, 2 * K if False else 6)) for l in range(n)]      # own state (relative) x environment sums (q, sigma m, p on y bonds and x bonds)
if a.quad: th["e2"] = [jnp.zeros((4, 6)) for l in range(n)]
if a.pair: th["F"] = jnp.zeros(nO)
if a.flip: pass
cO, cJ, cB0 = map(jnp.asarray, (np.where(cO < 0, nO, cO), cJ, cB[0])); nbB = jnp.asarray(geo.nbB); eye = jnp.eye(L); sB = [jnp.asarray(np.bincount(cB[0].ravel(), minlength=nBc) ** -0.5 * np.sqrt(1.0)), None][0]
sO = np.append(np.bincount(cl["O"][0][cl["O"][0] >= 0], minlength=nO) ** -0.5, 0); sJ = np.bincount(cl["J"][0].ravel(), minlength=nJ) ** -0.5; scale = dict(O=jnp.asarray(sO[:-1]), J=jnp.asarray(sJ), B=0.02)
def expand(th):
    O = jnp.append(th["O"] * scale["O"], 0.0)[cO]; Ph = [p + o @ p for p, o in zip(Phi0, O)]; J = th["J0"][cJ] if "J0" in th else (th["J"])[cJ]
    Bs = [jnp.zeros((L, L)).at[jnp.arange(L)[:, None], nbB].add(b[cB0]) for b in th["B"]]
    out = dict(Ph=Ph, J=J, Bs=Bs)
    if a.pair: out["F"] = Ph[0] @ Ph[1].T + jnp.append(th["F"] * scale["O"], 0.0)[cO[0]]
    return out
ydir = np.array([geo.nb[0, d] % LY != 0 and geo.nb[0, d] // LY == 0 for d in range(K)]); iy, ix = np.where(ydir)[0], np.where(~ydir)[0]
def logpsi(th, ex, x):               # x: (2, L) occupations 0/1
    up, dn = x[0], x[1]; q, s = up + dn - 1.0, up - dn; p = q * q; j = 0.5 * (q @ ex["J"][0] @ q + s @ ex["J"][1] @ s + p @ ex["J"][2] @ p)
    pos = [jnp.nonzero(o, size=NU)[0] for o in (up, dn)]
    en = jnp.stack([q[nb[:, iy]].sum(1), q[nb[:, ix]].sum(1), s[nb[:, iy]].sum(1), s[nb[:, ix]].sum(1), p[nb[:, iy]].sum(1), p[nb[:, ix]].sum(1)], 1)
    def W(t, last):
        o, b, sg = (up, dn, 1.0) if t == 0 else (dn, up, -1.0); idx = (o + 2 * b).astype(int); e = en * jnp.array([1, 1, sg, sg, 1, 1]); M = last
        for l in reversed(range(n)):
            f = th["f"][l]; h = f[2] * b + f[1] * o
            if a.env: h = h + (th["e"][l][idx] * e).sum(1)
            if a.quad: h = h + (th["e2"][l][idx] * e * e).sum(1)
            M = jnp.exp(h)[:, None] * M
            M = (ex["Bs"][l] if l else ex["Bs"][l][pos[t]]) @ M
        return M
    if a.pair: M = W(0, ex["F"] @ W(1, eye).T) if False else W(0, eye) @ ex["F"] @ W(1, eye).T; sg, ld = jnp.linalg.slogdet(M); return sg, ld + j
    s1, l1 = jnp.linalg.slogdet(W(0, ex["Ph"][0])); s2, l2 = jnp.linalg.slogdet(W(1, ex["Ph"][1])); return s1 * s2, l1 + l2 + j
def full(th, ex, x):
    if not a.flip: return logpsi(th, ex, x)
    s1, l1 = logpsi(th, ex, x); s2, l2 = logpsi(th, ex, x[::-1]); m = jnp.maximum(l1, l2); v = s1 * jnp.exp(l1 - m) + a.flip * s2 * jnp.exp(l2 - m); return jnp.sign(v), jnp.log(jnp.abs(v) + 1e-300) + m
nn = jnp.asarray(lat.nn)
def propose(key, x):                 # hops, neighbour swaps, long swaps
    k = jax.random.split(key, 5); c = jax.random.uniform(k[0]); i = jax.random.randint(k[1], (), 0, L); jn = nn[i, jax.random.randint(k[2], (), 0, 4)]; jj = jnp.where(c < 0.1, (i + 1 + jax.random.randint(k[3], (), 0, L - 1)) % L, jn); sp = jax.random.randint(k[4], (), 0, 2)
    y = x.at[:, i].set(x[:, jj]).at[:, jj].set(x[:, i]); h = x.at[sp, i].set(x[sp, jj]).at[sp, jj].set(x[sp, i]); return jnp.where(c < 0.45, y, h)
@jax.jit
def sample(th, x, key, m):
    ex = expand(th); f = jax.vmap(lambda y: full(th, ex, y)[1])
    def body(c, k): x, l = c; k1, k2 = jax.random.split(k); y = jax.vmap(propose)(jax.random.split(k1, len(x)), x); ly = f(y); ac = jnp.log(jax.random.uniform(k2, (len(x),))) < 2 * (ly - l); return (jnp.where(ac[:, None, None], y, x), jnp.where(ac, ly, l)), ac.mean()
    (x, l), ac = jax.lax.scan(body, (x, f(x)), jax.random.split(key, L)); return x, ac.mean()
bonds = np.array([(i, int(lat.nn[i, d])) for i in range(L) for d in range(4)]); BI, BJ = map(jnp.asarray, bonds.T); MC = 300
@jax.jit
def eloc(th, X):
    ex = expand(th)
    def one(x):
        s0, l0 = full(th, ex, x); ok = jnp.concatenate([(x[t, BI] > 0) & (x[t, BJ] == 0) for t in (0, 1)]); ids = jnp.nonzero(ok, size=MC, fill_value=-1)[0]
        def term(k): t, b = k // len(BI), k % len(BI); y = x.at[t, BI[b]].set(0.0).at[t, BJ[b]].set(1.0); s, l = full(th, ex, y); pos = x[t]; i, j = BI[b], BJ[b]; lo, hi = jnp.minimum(i, j), jnp.maximum(i, j); r = jnp.arange(L); jw = 1 - 2 * ((pos * ((r > lo) & (r < hi))).sum() % 2); return jnp.where(k >= 0, -s * s0 * jw * jnp.exp(l - l0), 0.0)
        return jax.vmap(term)(ids).sum() + 8.0 * (x[0] * x[1]).sum(), ok.sum()
    return jax.lax.map(one, X, batch_size=8)
flat0, unr = ravel_pytree(th)
@jax.jit
def jac(th, X): return jax.lax.map(lambda x: ravel_pytree(jax.grad(lambda t: full(t, expand(t), x)[1])(th))[0], X, batch_size=16)
key = jax.random.PRNGKey(a.seed); c0 = H.random_conf(lat, a.chains, NU, NU, 3); x = jnp.asarray(np.stack([c0 & 1, c0 >> 1], 1), jnp.float64); out = open(f"/home/claude/runs/proto_{a.name}.log", "a"); t0 = time.time()
if a.init: d = np.load(a.init); th = unr(jnp.asarray(d["flat"])) if len(d["flat"]) == len(flat0) else th; x = jnp.asarray(d["x"][:a.chains])
pre = ravel_pytree(jax.tree.map(jnp.ones_like, th) | dict(J=scale["J"], B=[jnp.full(nBc, scale["B"])] * n))[0]; print(json.dumps(vars(a)), "params", len(flat0), flush=True)
for q in range(25 if not a.init else 4): key, k = jax.random.split(key); x, ac = sample(th, x, k, 0)
for it in range(a.steps):
    t1 = time.time(); Xs = []
    for p in range(a.per):
        for q in range(a.sweeps): key, k = jax.random.split(key); x, ac = sample(th, x, k, 0)
        Xs.append(x)
    X = jnp.concatenate(Xs); t2 = time.time(); e, nk = eloc(th, X); e = np.asarray(e); assert int(nk.max()) <= MC, int(nk.max()); t3 = time.time(); O = np.asarray(jac(th, X)) * np.asarray(pre); O = O - O.mean(0); ns = len(e); med = np.median(e); s = 1.4826 * np.median(abs(e - med)); ec = np.clip(e, med - 6 * s, med + 6 * s); ec = ec - ec.mean()
    S = O.T @ O / ns; dg = np.diag(S); g = O.T @ ec / ns; dx = sl.solve(S + np.diag(a.shift * dg + 1e-3 * dg.mean()), g, assume_a="pos"); step = a.lr * dx; q = np.sqrt(step @ S @ step); step *= min(1, 0.3 / q); th = unr(ravel_pytree(th)[0] - step * np.asarray(pre)); cm = e.reshape(a.per, -1).mean(0)
    line = f"{it + 1} E {e.mean() / L:.5f} +- {cm.std() / np.sqrt(len(cm)) / L:.5f} var {e.var() / L:.4f} |d| {q:.3g} acc {float(ac):.3f} t {t2 - t1:.1f}+{t3 - t2:.1f}+{time.time() - t3:.1f}"; print(line, flush=True); out.write(line + "\n"); out.flush()
    if time.time() - t0 > a.sec: break
np.savez(f"/home/claude/runs/proto_{a.name}.npz", flat=np.asarray(ravel_pytree(th)[0]), x=np.asarray(x))
