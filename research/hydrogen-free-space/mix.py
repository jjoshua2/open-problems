"""Does the official sampler mix on this state? Same start, burn-in, moves per sample and samples per chain as the
verifier on a GPU (256 recorded samples per chain), with fewer chains and single precision; R-hat of log|psi|."""
import sys, pickle, time
sys.path.insert(0, "/home/user/qv")
import jax, jax.numpy as jnp, numpy as np, wf
from qrec_verify import stats, molecule as M
ck, n, Rs, nc = sys.argv[1], int(sys.argv[2]), [float(r) for r in sys.argv[3].split(",")], int(sys.argv[4])
rec = int(sys.argv[5]) if len(sys.argv) > 5 else 256
p = jax.tree.map(lambda v: jnp.asarray(v, jnp.float32), pickle.load(open(ck, "rb"))["p"])
@jax.jit
def run(p, R, x, key, step, nm):
    g = wf.geometry(p, R); f = jax.vmap(lambda z: wf.logpsi(p, g, z)[1])
    def body(i, s):
        x, lp, key, acc = s; key, k1, k2 = jax.random.split(key, 3)
        y = x+step*jax.random.normal(k1, x.shape, x.dtype); l2 = f(y); ok = jnp.log(jax.random.uniform(k2, lp.shape)) < 2*(l2-lp)
        return jnp.where(ok[:, None], y, x), jnp.where(ok, l2, lp), key, acc+jnp.mean(ok)
    x, lp, key, acc = jax.lax.fori_loop(0, nm, body, (x, f(x), key, 0.)); return x, lp, key, acc/nm
for Rv in Rs:
    t0 = time.time(); mol = M.molecule_of(dict(model="Hchain", lattice="chain", n_sites=n, boundary="O", instance_id="x", params=dict(R=Rv, basis="none", N_up=n//2, N_dn=n//2)))
    R = jnp.asarray(wf.chain(n, Rv), jnp.float32); key = jax.random.PRNGKey(5); step = .2
    x = jnp.asarray(M.start_positions(np.random.default_rng(5), mol, nc, .5).reshape(nc, -1), jnp.float32)
    for b in range(80):
        x, lp, key, acc = run(p, R, x, key, step, 50)
        if b < 64: step *= float(np.exp(.5*(acc-.5)))
    L, S = [], []
    for b in range(rec):
        x, lp, key, acc = run(p, R, x, key, step, 50); L.append(np.asarray(lp))
        z = np.asarray(x).reshape(nc, n, 3); c = np.argmin(((z[:, :, None]-np.asarray(R))**2).sum(-1), -1); s = np.where(np.arange(n) < n//2, 1, -1)
        m = np.zeros((nc, n)); np.add.at(m, (np.arange(nc)[:, None], c), s); S.append((m*(-1)**np.arange(n)).sum(1)/n)   # staggered moment
    L, S = np.array(L).T, np.array(S).T
    print(f"N {n} R {Rv} step {step:.3f} Rhat log|psi| " + " ".join(f"{k}:{stats.rhat(L[:, :k])['rhat']:.3f}" for k in (64, 128, 256) if k <= rec)
          + f"  staggered moment {stats.rhat(S)['rhat']:.3f}  start value {S[:,0].mean():.3f} later {S[:,rec//2:].mean():.3f} rms {S.std():.3f} {time.time()-t0:.0f}s", flush=True)
