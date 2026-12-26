"""Independent fixed-parameter VMC evaluation of a saved G-HFDS checkpoint (2 seeds run separately).
Reuses the training sampler moves; records per-block mean local energies and checkpoints sampler state."""
import os
os.environ.setdefault("JAX_PLATFORMS", "cpu")
import sys, json, time, argparse
import numpy as np
import jax, jax.numpy as jnp
import tj_common as T
import ghfds as G
import tj_energy as E

ap = argparse.ArgumentParser()
ap.add_argument("name"); ap.add_argument("ckpt"); ap.add_argument("--seed", type=int, required=True)
ap.add_argument("--chains", type=int, default=256); ap.add_argument("--burn", type=int, default=30)
ap.add_argument("--blocks", type=int, default=200); ap.add_argument("--sweeps", type=int, default=2)
ap.add_argument("--out", required=True)
a = ap.parse_args()
inst = T.load_instance(a.name)
cl, pp = T.cluster_and_bonds(inst)
n, nu, nd = inst["n_sites"], pp["n_up"], pp["n_dn"]
hi, H, _, _ = E.verifier_system(inst)
bonds = np.array([[i, j] for i, j, _ in cl["nn"]], dtype=np.int32)
d = np.load(a.ckpt, allow_pickle=True)
nh = d["p0"].shape[1]; width = d["p2"].shape[1]
w, v, h = T.free_orbitals(inst, cl)
p = G.init_params(jax.random.PRNGKey(0), n, nu, nd, nh, width, v[:, :nu], v[:, :nd])
leaves, td = jax.tree.flatten(p)
p = jax.tree.unflatten(td, [jnp.asarray(d[f"p{i}"]) for i in range(len(leaves))])
f1, fb = G.make_logpsi(n, nu, nd, nh)
logabs = jax.jit(lambda p, x: fb(p, x).real)
eloc_b = jax.jit(lambda p, X: E.local_energy(fb, p, H, X).real)

def sweep(p, X, key, lp):
    def body(c, carry):
        X, key, lp, acc = carry
        key, k1, k2, k3, k4 = jax.random.split(key, 5)
        nc = X.shape[0]
        b = jax.random.randint(k1, (nc,), 0, len(bonds))
        bi, bj = jnp.asarray(bonds)[b, 0], jnp.asarray(bonds)[b, 1]
        ri = jax.random.randint(k2, (nc,), 0, n)
        rj = (ri + jax.random.randint(k3, (nc,), 1, n)) % n
        use_bond = jax.random.uniform(k4, (nc,)) >= 0.25
        i = jnp.where(use_bond, bi, ri); j = jnp.where(use_bond, bj, rj)
        def one(s, a_, b_):
            s2 = s.at[a_].set(s[b_]).at[b_].set(s[a_])
            return s2.at[n + a_].set(s[n + b_]).at[n + b_].set(s[n + a_])
        Xp = jax.vmap(one)(X, i, j)
        lpp = logabs(p, Xp)
        key, ku = jax.random.split(key)
        accept = jnp.log(jax.random.uniform(ku, (nc,))) < 2 * (lpp - lp)
        X = jnp.where(accept[:, None], Xp, X)
        lp = jnp.where(accept, lpp, lp)
        return X, key, lp, acc + accept.mean()
    return jax.lax.fori_loop(0, n, body, (X, key, lp, 0.0))

@jax.jit
def block(p, X, key, lp):
    def one(c, carry):
        X, key, lp, acc = carry
        X, key, lp, ac = sweep(p, X, key, lp)
        return X, key, lp, acc + ac / n
    X, key, lp, acc = jax.lax.fori_loop(0, a.sweeps, one, (X, key, lp, 0.0))
    return X, key, lp, acc / a.sweeps

state_f = a.out + ".state.npz"
if os.path.exists(state_f):
    s = np.load(state_f)
    X = jnp.asarray(s["X"]); key = jnp.asarray(s["key"]); done = int(s["done"]); burned = bool(s["burned"])
    means = list(s["means"]); ses = list(s["ses"])
    print("resume", done, flush=True)
else:
    rng = np.random.default_rng(a.seed)
    base = np.array([1] * nu + [2] * nd + [0] * (n - nu - nd))
    X = []
    for _ in range(a.chains):
        perm = rng.permutation(base)
        X.append(np.concatenate([(perm == 2), (perm == 1)]))
    X = jnp.asarray(np.array(X), dtype=jnp.int8)
    key = jax.random.PRNGKey(a.seed + 7919)
    done = 0; burned = False; means = []; ses = []
lp = logabs(p, X)
t0 = time.time()
def save():
    np.savez(state_f + ".tmp.npz", X=np.asarray(X), key=np.asarray(key), done=done, burned=burned,
             means=np.array(means), ses=np.array(ses))
    os.replace(state_f + ".tmp.npz", state_f)
if not burned:
    for _ in range(a.burn):
        X, key, lp, acc = block(p, X, key, lp)
    burned = True; save()
while done < a.blocks:
    X, key, lp, acc = block(p, X, key, lp)
    el = np.asarray(eloc_b(p, X))
    means.append(float(el.mean())); ses.append(float(el.std()))
    done += 1
    if done % 10 == 0:
        save()
save()
m = np.array(means)
# block means are averages over chains; SE from block-to-block scatter (blocks separated by sweeps)
E_mean = m.mean(); se = m.std(ddof=1) / np.sqrt(len(m))
print(f"{a.ckpt} seed {a.seed} blocks {len(m)} samples {len(m)*a.chains} E {E_mean:.6f} se {se:.6f} per_site {E_mean/n:.7f} t {time.time()-t0:.0f}s", flush=True)
