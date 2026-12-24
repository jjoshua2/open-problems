import os, sys, time, numpy as np, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bcc27 as b, jax, jax.numpy as jnp
rs = float(sys.argv[1]); ck = sys.argv[2]; out = sys.argv[3]
chains = int(os.environ.get("CHAINS", 32)); draws = int(os.environ.get("DRAWS", 16)); burn = int(os.environ.get("BURN", 80)); seed = int(os.environ.get("SEED", 7))
C = b.Cell(rs); P0 = b.init(C)
z = np.load(ck); P = {k: jnp.asarray(z[k] if k in z.files else P0[k], float) for k in P0}
loc = jax.jit(b.make_local(C)); LP = jax.jit(jax.vmap(lambda x: b.logpsi(C, P, x.reshape(b.N, 3)).real))
E_b = jax.jit(jax.vmap(lambda x: loc(P, x)[0].real))
A = jnp.asarray(C.A); NC = 81
def sweep(x, lp, key, step):
    for j in range(b.N):
        key, k1, k2 = jax.random.split(key, 3)
        prop = x.reshape(-1, b.N, 3).at[:, j].add(step * jax.random.normal(k1, (len(x), 3)))
        f = prop @ jnp.asarray(C.Ainv); prop = ((f - jnp.floor(f)) @ A).reshape(-1, NC)
        l2 = LP(prop); u = jnp.log(jax.random.uniform(k2, (len(x),))) < 2 * (l2 - lp)
        x = jnp.where(u[:, None], prop, x); lp = jnp.where(u, l2, lp)
    return x, lp, key
sweep = jax.jit(sweep)
key = jax.random.key(seed)
x = (jax.random.uniform(key, (chains, b.N, 3)) @ A).reshape(chains, NC)
lp = LP(x); step = 0.1 * C.L
for it in range(burn): x, lp, key = sweep(x, lp, key, step)
Es = []; Xs = []
for d in range(draws):
    for _ in range(3): x, lp, key = sweep(x, lp, key, step)
    Es.append(np.asarray(E_b(x))); Xs.append(np.asarray(x) * rs)
E = np.stack(Es, 1); X = np.stack(Xs, 1)
cm = E.mean(1)
np.savez(out, X=X.reshape(-1, NC), E=E.reshape(-1), rs=rs)
print(json.dumps(dict(rs=rs, ck=ck, E=float(E.mean()), se=float(cm.std(ddof=1)/np.sqrt(chains)), sd=float(E.std()), q=[float(q) for q in np.quantile(E, [0.001,0.01,0.5,0.99,0.999])], n=int(E.size))), flush=True)
