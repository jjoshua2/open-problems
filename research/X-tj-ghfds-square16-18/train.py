"""VMC training of G-HFDS on a QMBL t-J instance with MinSR. Checkpoints to ckpt_<name>.npz."""
import os
os.environ.setdefault("JAX_PLATFORMS", "cpu")
import sys, time, json, argparse
import numpy as np
import jax
import jax.numpy as jnp
import tj_common as T
import ghfds as G
import tj_energy as E


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--nh", type=int, default=4)
    ap.add_argument("--width", type=int, default=32)
    ap.add_argument("--chains", type=int, default=256)
    ap.add_argument("--sweeps", type=int, default=2, help="sweeps between recorded samples")
    ap.add_argument("--steps", type=int, default=400)
    ap.add_argument("--lr", type=float, default=0.02)
    ap.add_argument("--diag", type=float, default=1e-3)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--tag", default="")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--minutes", type=float, default=1e9)
    ap.add_argument("--exact-every", type=int, default=25)
    a = ap.parse_args()

    inst = T.load_instance(a.name)
    cl, pp = T.cluster_and_bonds(inst)
    n, nu, nd = inst["n_sites"], pp["n_up"], pp["n_dn"]
    hi, H, _, _ = E.verifier_system(inst)
    bonds = np.array([[i, j] for i, j, _ in cl["nn"]], dtype=np.int32)
    f1, fb = G.make_logpsi(n, nu, nd, a.nh)
    tag = a.tag or f"{a.name}_nh{a.nh}"
    ckpt = f"ckpt_{tag}.npz"
    logf = open(f"train_{tag}.log", "a")

    def log(*s):
        msg = " ".join(str(x) for x in s)
        print(msg, flush=True)
        logf.write(msg + "\n"); logf.flush()

    w, v, h = T.free_orbitals(inst, cl)
    rng = np.random.default_rng(a.seed)
    params = G.init_params(jax.random.PRNGKey(a.seed), n, nu, nd, a.nh, a.width, v[:, :nu], v[:, :nd], scale=1e-2)
    leaves, treedef = jax.tree.flatten(params)
    step0 = 0
    key = jax.random.PRNGKey(a.seed + 123)

    # sampler state
    base = np.array([1] * nu + [2] * nd + [0] * (n - nu - nd))
    X = []
    for _ in range(a.chains):
        perm = rng.permutation(base)
        X.append(np.concatenate([(perm == 2), (perm == 1)]))
    X = jnp.asarray(np.array(X), dtype=jnp.int8)

    if a.resume and os.path.exists(ckpt):
        d = np.load(ckpt, allow_pickle=True)
        params = jax.tree.unflatten(treedef, [jnp.asarray(d[f"p{i}"]) for i in range(len(leaves))])
        step0 = int(d["step"])
        X = jnp.asarray(d["X"])
        key = jnp.asarray(d["key"])
        rng.bit_generator.state = json.loads(str(d["rng"]))
        log("resumed", ckpt, "at step", step0)

    logabs = lambda p, x: fb(p, x).real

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
            i = jnp.where(use_bond, bi, ri)
            j = jnp.where(use_bond, bj, rj)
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
    def sample_block(p, X, key, lp):
        def one(c, carry):
            X, key, lp, acc = carry
            X, key, lp, ac = sweep(p, X, key, lp)
            return X, key, lp, acc + ac / n
        X, key, lp, acc = jax.lax.fori_loop(0, a.sweeps, one, (X, key, lp, 0.0))
        return X, key, lp, acc / a.sweeps

    eloc_fn = lambda p, X: E.local_energy(fb, p, H, X).real

    def grad_one(p, x):
        return jax.grad(lambda p: f1(p, x).real)(p)

    grads_b = jax.jit(jax.vmap(grad_one, in_axes=(None, 0)))
    eloc_b = jax.jit(eloc_fn)
    logabs_b = jax.jit(logabs)

    # exact enumeration data (small spaces only)
    exact = None
    sp_path = f"H_{n}.npz"
    if os.path.exists(sp_path) and os.path.exists(f"states_{n}.npy"):
        import scipy.sparse as sp
        exact = (np.load(f"states_{n}.npy"), sp.load_npz(sp_path), np.load(f"gs_{n}.npy"))

    def exact_energy(p):
        states, Hm, gs = exact
        lps = []
        for s0 in range(0, len(states), 16384):
            lps.append(np.asarray(logabs_b(p, states[s0:s0 + 16384])))
        lp = np.concatenate(lps)
        # sign
        sgn = []
        for s0 in range(0, len(states), 16384):
            z = np.asarray(fb(p, states[s0:s0 + 16384]))
            sgn.append(np.real(np.exp(1j * z.imag)))
        psi = np.exp(lp - lp.max()) * np.concatenate(sgn)
        nrm = psi @ psi
        return float(psi @ (Hm @ psi) / nrm), float((psi @ gs) ** 2 / nrm)

    lp = logabs_b(params, X)
    t_start = time.time()
    npar = sum(int(np.size(l)) for l in jax.tree.leaves(params))
    log(f"start {tag} nh={a.nh} width={a.width} params={npar} chains={a.chains} steps={a.steps} lr={a.lr} diag={a.diag}")
    hist = []
    for step in range(step0, a.steps):
        X, key, lp, acc = sample_block(params, X, key, lp)
        el = eloc_b(params, X)
        # drop non-finite (nodes)
        good = jnp.isfinite(el)
        Xs, els = X[good], el[good]
        g = grads_b(params, Xs)
        gl, gtree = jax.tree.flatten(g)
        S = len(els)
        O = jnp.concatenate([gg.reshape(S, -1) for gg in gl], axis=1)
        O = O - O.mean(0, keepdims=True)
        ec = els - els.mean()
        # MinSR: dtheta = O^T (O O^T + diag*S/ ... )^{-1} ec * (-lr)  (energy gradient = 2 <ec O>)
        Tm = O @ O.T
        Tm = Tm + a.diag * jnp.trace(Tm) / S * jnp.eye(S) + 1e-10 * jnp.eye(S)
        alpha = jnp.linalg.solve(Tm, ec)
        dth = O.T @ alpha
        upd = []
        k = 0
        for l in leaves:
            sz = int(np.size(l))
            upd.append(dth[k:k + sz].reshape(l.shape))
            k += sz
        # gradient of energy is 2*mean(ec*O); solve gives direction; scale lr
        params = jax.tree.unflatten(treedef, [l - a.lr * 2.0 * u for l, u in zip(jax.tree.leaves(params), upd)])
        leaves = jax.tree.leaves(params)
        lp = logabs_b(params, X)
        m, s = float(els.mean()), float(els.std() / np.sqrt(len(els)))
        line = f"step {step+1} E {m:.6f} se {s:.6f} acc {float(acc):.3f} t {time.time()-t_start:.0f}s"
        if exact is not None and ((step + 1) % a.exact_every == 0 or step == step0):
            ee, ov = exact_energy(params)
            line += f" exact {ee:.8f} overlap2 {ov:.6f}"
        log(line)
        hist.append(m)
        if (step + 1) % 10 == 0 or step + 1 == a.steps:
            tmp = ckpt + ".tmp.npz"
            np.savez(tmp, step=step + 1, X=np.asarray(X), key=np.asarray(key), rng=json.dumps(rng.bit_generator.state),
                     **{f"p{i}": np.asarray(l) for i, l in enumerate(leaves)})
            os.replace(tmp, ckpt)
        if (time.time() - t_start) / 60 > a.minutes:
            log("time budget reached; checkpoint saved at step", step + 1)
            break
    if exact is not None:
        ee, ov = exact_energy(params)
        log(f"FINAL exact energy {ee:.10f} overlap2 {ov:.6f}")


if __name__ == "__main__":
    main()
