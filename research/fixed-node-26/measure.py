"""Energy of a dressed state from my own sampling: python measure.py weights.npz seed chains draws [random]      env NE, RS, FORM
E_L of the front + K |grad chi|^2 over psi'^2 (same mean as the true local energy), exact gradients.  Chains start from stored positions, or from uniform random ones."""
import os, sys, time, json
import newton as nw, numpy as np, jax, jax.numpy as jnp, fn
def energy(Pt, Pr, D, T0, xs, o, F=[None]):
    if D is None: return o[..., 4]
    if F[0] is None: A = nw.factor([1., *D[1:]], T0); F[0] = nw.pmap(lambda p, y: jax.grad(lambda z: A(p[0], p[1], z))(y))
    J = lambda P: {k: jnp.asarray(v) for k, v in P.items()}; d = F[0]((J(Pt), J(Pr)), xs.reshape(-1, nw.N, 2)); return o[..., 4] + nw.K * D[0]**2 * (d * d).sum((1, 2)).reshape(o.shape[:2])
if __name__ == "__main__":
    seed, ch, dr = map(int, sys.argv[2:5]); Pt, Pr, D, T0, x = nw.load(sys.argv[1]); t = time.time(); rand = len(sys.argv) > 5
    x = fn.start(ch, seed) if rand else x[np.random.default_rng(seed).choice(len(x), ch, replace=ch > len(x))]; xs, o, acc = nw.sample(Pt, Pr, D, T0, x, seed, 120 if rand else 20, dr); ts = time.time() - t; e = energy(Pt, Pr, D, T0, xs, o)
    m, se = fn.mean_se(e); b = e.reshape(ch, -1); r = dict(E=round(m, 2), se=round(se, 2), sd=round(float(b.std()), 1), rhat=[round(float(fn.rhat(b)), 4), round(float(fn.rhat(o[..., 0])), 4)], samples=b.size, acceptance=[round(float(a), 2) for a in acc], start="random" if rand else "stored", halves=[round(float(b[:, :dr // 2].mean()), 1), round(float(b[:, dr // 2:].mean()), 1)], largest=round(float(b.max()), 0), seconds=[round(ts), round(time.time() - t)])
    print(json.dumps(r), flush=True); np.savez(sys.argv[1].replace(".npz", f"_e{seed}.npz"), e=e, x=xs[:, -1], l=o[..., 0])
