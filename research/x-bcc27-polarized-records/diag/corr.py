import os, sys, numpy as np, json
sys.path.insert(0, '/workspace/x_bcc27_pol')
import bcc27 as b, jax, jax.numpy as jnp
rs = float(sys.argv[1]); ck = sys.argv[2]; crystal = os.environ.get('CRYSTAL', '0') == '1'
chains = 32; draws = int(os.environ.get('DRAWS', 24)); burn = 100; seed = int(os.environ.get('SEED', 7)); start = sys.argv[3] if len(sys.argv) > 3 else 'uniform'
C = b.Cell(rs); P0 = b.init(C, crystal)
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
if start == 'uniform': x = (jax.random.uniform(key, (chains, b.N, 3)) @ A).reshape(chains, NC)
else:
    fr = float(start); k1, k2 = jax.random.split(key)
    x = ((jax.random.uniform(k1, (chains, 1, 3)) + fr * (jax.random.uniform(k2, (chains, b.N, 3)) - 0.5)) @ A).reshape(chains, NC)
lp = LP(x); step = 0.1 * C.L
for it in range(burn): x, lp, key = sweep(x, lp, key, step)
Es = []; Vs = []; Xs = []
for d in range(draws):
    for _ in range(3): x, lp, key = sweep(x, lp, key, step)
    X = np.asarray(x); Es.append(np.asarray(E_b(x))); Vs.append(np.array([1e6 / b.N * float(C.vfun(jnp.asarray(xx * rs))) for xx in X])); Xs.append(X * rs)
E = np.stack(Es, 1); V = np.stack(Vs, 1); T = E - V
Ec = E + T   # our T was half the true kinetic
def se(M): return M.mean(1).std(ddof=1) / np.sqrt(chains)
np.savez(sys.argv[4], X=np.stack(Xs, 1).reshape(-1, NC), E=E.reshape(-1), Ecorr=Ec.reshape(-1), rs=rs)
print(json.dumps(dict(rs=rs, ck=ck, start=start, crystal=crystal, E_ours=float(E.mean()), se_ours=float(se(E)), T_ours=float(T.mean()), E_corrected=float(Ec.mean()), se_corr=float(se(Ec)), V=float(V.mean()), n=int(E.size))), flush=True)
