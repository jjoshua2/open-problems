"""VMC training of HFDS on a QMBL 2D Hubbard instance with MinSR.

Checkpoints (params, Adam-free; sampler chains, step, numpy RNG state, energy history) go to ckpt_<tag>.npz
so a killed run warm-starts with --resume.
Usage: train.py <instance json> --nh 8 --steps 300 ...
"""
import os
os.environ.setdefault("JAX_PLATFORMS", "cpu")
import sys, time, json, argparse
import numpy as np
import jax
import jax.numpy as jnp

sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
from qrec_verify import hamiltonians as Hm
from qrec_verify import instance as I
import hfds as G


def peak_rss_mb():
    for line in open("/proc/self/status"):
        if line.startswith("VmHWM"):
            return int(line.split()[1]) / 1024
    return -1.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inst")
    ap.add_argument("--nh", type=int, default=8)
    ap.add_argument("--width", type=int, default=32)
    ap.add_argument("--chains", type=int, default=256)
    ap.add_argument("--sweeps", type=int, default=2)
    ap.add_argument("--steps", type=int, default=300)
    ap.add_argument("--lr", type=float, default=0.02)
    ap.add_argument("--diag", type=float, default=1e-3)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--tag", default="")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--minutes", type=float, default=1e9)
    ap.add_argument("--no-jastrow", action="store_true")
    ap.add_argument("--clip", type=float, default=5.0, help="local-energy clipping in MAD units")
    ap.add_argument("--chunk", type=int, default=32, help="samples per chunk for local energy and Jacobian")
    ap.add_argument("--rss-cap-mb", type=float, default=1300, help="stop if peak RSS exceeds this")
    a = ap.parse_args()

    inst = json.load(open(a.inst))
    n = inst["n_sites"]
    hp = I.hubbard_params(inst)
    nu, nd, U = hp["n_up"], hp["n_dn"], hp["U"]
    lx, ly = I.lattice_dims(inst)
    axes = I.boundary_axes(inst)
    hi, H, g = Hm.hubbard(lx, ly, nu, nd, U, hp["t1"], hp["t2"], axes, hp["V1"], hp["V2"])
    nn, _ = Hm.square_bonds(lx, ly, axes)
    nbr = [[] for _ in range(n)]
    for i, j, s in nn:
        nbr[i].append(j); nbr[j].append(i)
    maxnb = max(len(v) for v in nbr)
    NBR = np.full((n, maxnb), -1, dtype=np.int64)
    for i, v in enumerate(nbr):
        NBR[i, :len(v)] = v
    NBRJ = jnp.asarray(NBR)

    f1, fb = G.make_logpsi(n, nu, nd, a.nh)
    tag = a.tag or f"{inst['instance_id'].split('/')[1]}_nh{a.nh}"
    ckpt = f"ckpt_{tag}.npz"
    logf = open(f"train_{tag}.log", "a")

    def log(*s):
        msg = " ".join(str(x) for x in s)
        print(msg, flush=True)
        logf.write(msg + "\n"); logf.flush()

    _, ou = G.plane_wave_orbitals(lx, ly, nu, axes)
    _, od = G.plane_wave_orbitals(lx, ly, nd, axes)
    params = G.init_params(jax.random.PRNGKey(a.seed), n, nu, nd, a.nh, a.width, ou, od,
                           scale=1e-2, jastrow=not a.no_jastrow)
    rng = np.random.default_rng(a.seed)

    def rand_configs(k):
        out = []
        for _ in range(k):
            dn = np.zeros(n, dtype=np.int8); dn[rng.choice(n, nd, replace=False)] = 1
            up = np.zeros(n, dtype=np.int8); up[rng.choice(n, nu, replace=False)] = 1
            out.append(np.concatenate([dn, up]))
        return np.array(out)

    X = jnp.asarray(rand_configs(a.chains))
    step0 = 0
    hist = []
    if a.resume and os.path.exists(ckpt):
        d = np.load(ckpt, allow_pickle=True)
        params = {k: jnp.asarray(d["p_" + k]) for k in params}
        X = jnp.asarray(d["X"])
        step0 = int(d["step"])
        rng.bit_generator.state = json.loads(str(d["rng"]))
        hist = list(d["hist"])
        log(f"resumed from {ckpt} at step {step0}")

    # ---- sampler: single-electron hops to a neighbour (75%) or to any site (25%), per spin ----
    @jax.jit
    def sweep(params, X, key):
        def one_move(carry, key):
            X, acc = carry
            k1, k2, k3, k4, k5 = jax.random.split(key, 5)
            C = X.shape[0]
            spin = jax.random.randint(k1, (C,), 0, 2)
            src = jax.random.randint(k2, (C,), 0, n)
            nb_choice = jax.random.randint(k3, (C,), 0, maxnb)
            far = jax.random.randint(k3, (C,), 0, n)
            use_far = jax.random.uniform(k4, (C,)) < 0.25
            dst_nb = NBRJ[src, nb_choice]
            dst = jnp.where(use_far | (dst_nb < 0), far, dst_nb)
            rows = jnp.arange(C)
            off = spin * n
            occ_src = X[rows, off + src]
            occ_dst = X[rows, off + dst]
            valid = (occ_src == 1) & (occ_dst == 0) & (dst != src)
            Xp = X.at[rows, off + src].set(jnp.where(valid, 0, occ_src))
            Xp = Xp.at[rows, off + dst].set(jnp.where(valid, 1, occ_dst))
            lp = fb(params, X).real
            lpp = fb(params, Xp).real
            accept = valid & (jnp.log(jax.random.uniform(k5, (C,))) < 2 * (lpp - lp))
            Xn = jnp.where(accept[:, None], Xp, X)
            return (Xn, acc + accept.mean() / n), None
        keys = jax.random.split(key, a.sweeps * n)
        (X, acc), _ = jax.lax.scan(one_move, (X, 0.0), keys)
        return X, acc / a.sweeps

    # ---- local energy from verifier connections ----
    def eloc_chunk(params, X):
        xp, mels = H.get_conn_padded(X)
        B, M, D = xp.shape
        lp0 = fb(params, xp[:, 0])
        lpk = fb(params, xp.reshape(B * M, D)).reshape(B, M)
        return jnp.sum(mels * jnp.exp(lpk - lp0[:, None]), axis=1).real

    def eloc_batch(params, X):
        xp, mels = H.get_conn_padded(X)
        B, M, D = xp.shape
        lp0 = fb(params, xp[:, 0])
        lpk = fb(params, xp.reshape(B * M, D)).reshape(B, M)
        return jnp.sum(mels * jnp.exp(lpk - lp0[:, None]), axis=1).real

    flat_params, treedef = jax.tree.flatten(params)
    sizes = [x.size for x in flat_params]
    npar = sum(sizes)

    def unravel(theta):
        parts, i = [], 0
        for s, x in zip(sizes, flat_params):
            parts.append(theta[i:i + s].reshape(x.shape)); i += s
        return jax.tree.unflatten(treedef, parts)

    theta = jnp.concatenate([x.ravel() for x in flat_params])

    def logabs(theta, X):
        return fb(unravel(theta), X).real

    @jax.jit
    def sr_step(theta, X, lr, diag):
        C = X.shape[0]
        E = jnp.concatenate([eloc_chunk(unravel(theta), X[i:i + a.chunk]) for i in range(0, C, a.chunk)])
        med = jnp.median(E)
        mad = jnp.median(jnp.abs(E - med)) * 1.4826 + 1e-12
        Ec = jnp.clip(E, med - a.clip * mad, med + a.clip * mad)
        J = jnp.concatenate([jax.jacrev(lambda t, xx=X[i:i + a.chunk]: logabs(t, xx))(theta)
                             for i in range(0, C, a.chunk)])       # (C, npar), chunked
        Jc = J - J.mean(0)
        Ev = Ec - jnp.sum(Ec) / C
        Tm = Jc @ Jc.T / C + diag * jnp.eye(C)
        alpha = jnp.linalg.solve(Tm, Ev)
        dth = Jc.T @ alpha / C
        # simple norm cap
        nrm = jnp.linalg.norm(dth)
        dth = jnp.where(nrm * lr > 0.5, dth * 0.5 / (lr * nrm), dth)
        return theta - lr * dth, E.mean(), E.var(), jnp.max(jnp.abs(E - med))

    key = jax.random.PRNGKey(a.seed + 777 + step0)
    t0 = time.time()
    log(f"start {inst['instance_id']} nh={a.nh} width={a.width} chains={a.chains} npar={npar} step0={step0}")
    for step in range(step0, a.steps):
        key, k1 = jax.random.split(key)
        X, acc = sweep(unravel(theta), X, k1)
        lr = a.lr / (1 + step / a.lrdecay)
        theta, Em, Ev, Emax = sr_step(theta, X, lr, a.diag)
        hist.append([step, float(Em), float(jnp.sqrt(Ev / a.chains)), float(acc)])
        if step % 5 == 0 or step == a.steps - 1:
            log(f"step {step} E {float(Em):.5f} err {float(jnp.sqrt(Ev / a.chains)):.5f} var {float(Ev):.4f} acc {float(acc):.3f} t {time.time() - t0:.0f}s")
        if step % 10 == 0 or step == a.steps - 1 or (time.time() - t0) > a.minutes * 60:
            P = unravel(theta)
            np.savez(ckpt + ".tmp.npz", X=np.asarray(X), step=step + 1, rng=json.dumps(rng.bit_generator.state),
                     hist=np.array(hist), **{"p_" + k: np.asarray(v) for k, v in P.items()})
            os.replace(ckpt + ".tmp.npz", ckpt)
        hwm = peak_rss_mb()
        if hwm > a.rss_cap_mb:
            log(f"peak RSS {hwm:.0f} MB above cap {a.rss_cap_mb}, stopping")
            P = unravel(theta)
            np.savez(ckpt + ".tmp.npz", X=np.asarray(X), step=step + 1, rng=json.dumps(rng.bit_generator.state),
                     hist=np.array(hist), **{"p_" + k: np.asarray(v) for k, v in P.items()})
            os.replace(ckpt + ".tmp.npz", ckpt)
            break
        if not np.isfinite(float(Em)):
            log("non-finite energy, stopping"); break
        if (time.time() - t0) > a.minutes * 60:
            log("time budget reached"); break
    log(f"done peak_rss_mb {peak_rss_mb():.0f}")


if __name__ == "__main__":
    main()
