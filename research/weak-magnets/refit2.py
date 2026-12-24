"""Refit the pair function underneath the second-order factor, with the factor's own numbers, by stochastic reconfiguration.  Energies from pair.cpp, derivatives from entry/state.py (JAX).  Run it with the verifier's Python.
python refit2.py in.npz out.npz sup=2x2 bc=1,1 sym=0 steps=30 S=900 rate=.05 eps=1e-2 chains=32 maxt=3600        in.npz: name f x tw"""
import os, sys, time, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [here, os.path.join(here, "entry")]
import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, pair, cells, second, state
inp, out = sys.argv[1:3]; k = dict(q.split("=", 1) for q in sys.argv[3:]); g = lambda n, d: type(d)(k.get(n, d)); z = np.load(inp); name = str(z["name"]); L, M, b, J = cells.cell(name); N = L * M; sup = tuple(map(int, g("sup", "2x2").split("x"))); bc = tuple(map(int, g("bc", "1,1").split(",")))
cls, sg = cells.classes(L, M, sup, *bc, bool(g("sym", 0))); Kp = cls.max() + 1; import fit; v = fit.project(z["f"], cls, sg, Kp); s0 = np.abs(v).max(); v /= s0; print(name, Kp, "pair parameters; largest change of f from averaging", np.abs(fit.table(v, cls, sg) - z["f"] / s0).max(), flush=True)
c = pair.Cell(N, b, J, fit.table(v, cls, sg)); nr = second.near(c, -1); tw = np.array(z["tw"], float); C = g("chains", 32); x = np.concatenate([z["x"]] * (C // len(z["x"]) + 1))[:C]; K = np.zeros((N, N)); np.add.at(K, (c.bi, c.bj), c.J); K = K + K.T; one = state.build({"n_sites": N}); cl, sj = jnp.asarray(np.maximum(cls, 0)), jnp.asarray(np.where(cls >= 0, sg, 0.))
FREE = (0, 1, 2, 3, 7); SC = np.array([.1, 1., .3, .02, .3])          # t, m, log q, s, log k and their units
def logpsi(p, xi): t, m, q, s, kk = (p[Kp + a] for a in range(5)); return jnp.real(one(dict(f=p[:Kp][cl] * sj, K=jnp.asarray(K), t=t * SC[0], m=m, q=jnp.exp(q * SC[2]), s=s * SC[3], w=tw[4], k=jnp.exp(kk * SC[4])), xi[None])[0])
grad = jax.jit(jax.vmap(jax.grad(logpsi), (None, 0)))
def pack(v, tw): return np.concatenate([v, [tw[0] / SC[0], tw[1], np.log(tw[2]) / SC[2], tw[3] / SC[3], np.log(tw[7]) / SC[4]]])
def unpack(p): t = tw.copy(); q = p[Kp:]; t[0], t[1], t[2], t[3], t[7] = q[0] * SC[0], q[1], np.exp(q[2] * SC[2]), q[3] * SC[3], np.exp(q[4] * SC[4]); t[6] = 0.; return p[:Kp], t
p = pack(v, tw); S, rate, eps = g("S", 900), g("rate", .05), g("eps", 1e-2); n = S // C; t0 = time.time(); hist, av = [], []; steps = g("steps", 30)
for it in range(steps):
    v, t = unpack(p); c.f = fit.table(v, cls, sg); x, o, a, xs = second.run2(c, nr, x, t, 500 * g("seed", 1) + it, 20 if it == 0 else 3, n, 2, 1); t1 = time.time(); e = o[..., 4].ravel(); X = np.ascontiguousarray(xs.reshape(-1, N)).astype(np.int8); O = np.concatenate([np.asarray(grad(jnp.asarray(p), jnp.asarray(X[i:i + 32]))) for i in range(0, len(X), 32)])
    m = np.median(e); d = np.median(np.abs(e - m)); ok = np.isfinite(e) & np.isfinite(O).all(1); w = np.clip(e, m - 30 * d, m + 30 * d); O, w = O[ok], w[ok]; Y = O - O.mean(0); r = w - w.mean(); gr = Y.T @ r / len(r); A = Y.T @ Y / len(r); dg = np.sqrt(np.diag(A)) + 1e-10; A = A / dg / dg[:, None]; A[np.diag_indices(len(dg))] += eps; dp = -rate * np.linalg.solve(A, gr / dg) / dg
    sc = np.concatenate([np.full(Kp, .05 * np.abs(p[:Kp]).max()), np.full(5, .3)]); p = p + np.clip(dp, -sc, sc); p[:Kp] /= np.abs(p[:Kp]).max(); hist.append((w.mean() / N, r.std() / N / np.sqrt(len(r)), r.var() / N))
    if it >= steps * .6: av.append(p.copy())
    print(f"  step {it+1}: E/N {hist[-1][0]:.6f}({hist[-1][1]:.6f}) var/N {hist[-1][2]:.4f} last 5 {np.mean([h[0] for h in hist[-5:]]):.6f} tw {np.round(t[[0, 1, 2, 3, 7]], 3)} acc {a.mean():.3f} sample {t1-t0:.0f} s total {time.time()-t0:.0f} s", flush=True); q = np.mean(av, 0) if av else p; v, t = unpack(q); np.savez(out, name=name, f=fit.table(v, cls, sg), x=x, tw=t, hist=hist)
    if time.time() - t0 > g("maxt", 1e9): break
