"""Fast, low-RAM VMC + SR for 2D periodic square t-J model.

Ansatz: Gutzwiller-projected AGP (d-wave + staggered AF + period-8 stripe pairing channels)
        + C4v hole-hole & spin-spin 2-body Jastrow + local 3-body hole-spin-spin Jastrow.
Peak RAM < 400 MB on 1 CPU core. Full atomic checkpointing (<out_dir>/ckpt/) & op_verify.py --kernel.
"""
import argparse, json, math, os, pathlib, sys, time
import numpy as np
import jax
import jax.numpy as jnp
import flax.linen as nn
from flax import serialization

jax.config.update("jax_enable_x64", True)

def square_geom(L: int):
    N = L * L
    coords = np.array([(i // L, i % L) for i in range(N)], dtype=np.int32)
    dx = (coords[:, None, 0] - coords[None, :, 0]) % L
    dy = (coords[:, None, 1] - coords[None, :, 1]) % L
    trans_idx = dx * L + dy
    adx = np.minimum(dx, L - dx)
    ady = np.minimum(dy, L - dy)
    u = np.minimum(adx, ady)
    v = np.maximum(adx, ady)
    pairs = sorted({(int(u[i, j]), int(v[i, j])) for i in range(N) for j in range(N)})
    pair_map = {p: k for k, p in enumerate(pairs)}
    sym_idx = np.zeros((N, N), dtype=np.int32)
    for i in range(N):
        for j in range(N):
            sym_idx[i, j] = pair_map[(int(u[i, j]), int(v[i, j]))]
    stag = np.array([1.0 if ((i // L) + (i % L)) % 2 == 0 else -1.0 for i in range(N)], dtype=np.float64)
    stripe_af = np.array([stag[i] * math.cos(2.0 * math.pi * ((i // L) + 0.5) / L) for i in range(N)], dtype=np.float64)
    return trans_idx, sym_idx, len(pairs), stag, stripe_af

def init_dwave_fvec(L: int, mu: float = -0.25, delta_d: float = 0.55):
    N = L * L
    kx_vals = 2.0 * np.pi * np.arange(L) / L
    ky_vals = 2.0 * np.pi * np.arange(L) / L
    f_vec = np.zeros(N, dtype=np.float64)
    for dx in range(L):
        for dy in range(L):
            val = 0.0
            for kx in kx_vals:
                for ky in ky_vals:
                    ek = -2.0 * (math.cos(kx) + math.cos(ky)) - mu
                    dk = delta_d * (math.cos(kx) - math.cos(ky))
                    Ek = math.sqrt(ek * ek + dk * dk + 1e-12)
                    fk = dk / (ek + Ek) if abs(dk) > 1e-12 else (10.0 if ek < 0 else 0.0)
                    val += fk * math.cos(kx * dx + ky * dy)
            f_vec[dx * L + dy] = val / N
    f_vec /= (np.std(f_vec) + 1e-12)
    return f_vec

class TJAGPStripeJastrow(nn.Module):
    L: int
    n_up: int
    n_dn: int
    n_sym: int
    sym_idx: tuple
    trans_idx: tuple
    stag: tuple
    stripe_af: tuple

    @nn.compact
    def __call__(self, x):
        L = self.L
        N = L * L
        x = jnp.asarray(x, dtype=jnp.float64)
        single = (x.ndim == 1)
        if single:
            x = x[None, :]
        n_dn = x[:, :N]
        n_up = x[:, N:]
        h = 1.0 - (n_up + n_dn)
        sz = n_up - n_dn

        sym_idx = jnp.asarray(self.sym_idx, dtype=jnp.int32).reshape(N, N)
        trans_idx = jnp.asarray(self.trans_idx, dtype=jnp.int32).reshape(N, N)
        stag = jnp.asarray(self.stag, dtype=jnp.float64)
        stripe_af = jnp.asarray(self.stripe_af, dtype=jnp.float64)

        f_vec = self.param("f_trans", nn.initializers.zeros, (N,), jnp.float64)
        f_af = self.param("f_af", nn.initializers.zeros, (N,), jnp.float64)
        f_st = self.param("f_stripe", nn.initializers.zeros, (N,), jnp.float64)
        vh = self.param("v_hole", nn.initializers.zeros, (self.n_sym,), jnp.float64)
        vs = self.param("v_spin", nn.initializers.zeros, (self.n_sym,), jnp.float64)
        w3 = self.param("w3_body", nn.initializers.zeros, (4,), jnp.float64)

        F = f_vec[trans_idx] + stag[:, None] * f_af[trans_idx] + stripe_af[:, None] * f_st[trans_idx]
        Vh = vh[sym_idx]
        Vs = vs[sym_idx]

        def eval_one(nu_row, nd_row):
            iu = jnp.nonzero(nu_row > 0.5, size=self.n_up)[0]
            id_ = jnp.nonzero(nd_row > 0.5, size=self.n_dn)[0]
            M = F[iu[:, None], id_[None, :]]
            sign, logabs = jnp.linalg.slogdet(M)
            phase = jnp.where(sign < 0.0, jnp.pi, 0.0)
            return logabs.astype(jnp.complex128) + 1j * phase.astype(jnp.complex128)

        log_det = jax.vmap(eval_one)(n_up, n_dn)
        j_hole = 0.5 * jnp.einsum("bi,ij,bj->b", h, Vh, h)
        j_spin = 0.5 * jnp.einsum("bi,ij,bj->b", sz, Vs, sz)

        # Fast local 3-body hole-spin-spin & 4-body plaquette correlators on L x L grid
        h2 = h.reshape((-1, L, L))
        s2 = sz.reshape((-1, L, L))
        sx_p = jnp.roll(s2, -1, axis=1)
        sx_m = jnp.roll(s2, 1, axis=1)
        sy_p = jnp.roll(s2, -1, axis=2)
        sy_m = jnp.roll(s2, 1, axis=2)
        # 1. Hole between opposite NN spins along same axis: h(r) * (sz(r+x)sz(r-x) + sz(r+y)sz(r-y))
        t_linear = jnp.sum(h2 * (sx_p * sx_m + sy_p * sy_m), axis=(1, 2))
        # 2. Hole at corner of two perpendicular NN spins: h(r) * (sx_p + sx_m) * (sy_p + sy_m)
        t_corner = jnp.sum(h2 * (sx_p + sx_m) * (sy_p + sy_m), axis=(1, 2))
        # 3. Hole adjacent to NN spin bond on plaquette:
        sxy_p = jnp.roll(sx_p, -1, axis=2)
        h_plaq = h2 + jnp.roll(h2, -1, axis=1) + jnp.roll(h2, -1, axis=2) + jnp.roll(jnp.roll(h2, -1, axis=1), -1, axis=2)
        s_plaq_bonds = s2 * sx_p + s2 * sy_p + sx_p * sxy_p + sy_p * sxy_p
        t_plaq_hs = jnp.sum(h_plaq * s_plaq_bonds, axis=(1, 2))
        # 4. 4-spin plaquette product: sz(0,0) sz(1,0) sz(0,1) sz(1,1)
        t_plaq_4s = jnp.sum(s2 * sx_p * sy_p * sxy_p, axis=(1, 2))

        j3 = w3[0] * t_linear + w3[1] * t_corner + w3[2] * t_plaq_hs + w3[3] * t_plaq_4s
        out = log_det + (j_hole + j_spin + j3).astype(jnp.complex128)
        return out[0] if single else out

def build_model(inst: dict):
    L = int(round(inst["n_sites"] ** 0.5))
    p = inst["params"]
    trans_idx, sym_idx, n_sym, stag, stripe_af = square_geom(L)
    return TJAGPStripeJastrow(
        L=L,
        n_up=int(p["N_up"]),
        n_dn=int(p["N_dn"]),
        n_sym=n_sym,
        sym_idx=tuple(sym_idx.ravel().tolist()),
        trans_idx=tuple(trans_idx.ravel().tolist()),
        stag=tuple(stag.tolist()),
        stripe_af=tuple(stripe_af.tolist()),
    )

def build_bonds(L: int):
    nn_bonds = []
    for x in range(L):
        for y in range(L):
            i = x * L + y
            nn_bonds.append((i, ((x + 1) % L) * L + y))
            nn_bonds.append((i, x * L + ((y + 1) % L)))
    return np.array(nn_bonds, dtype=np.int32)

def make_local_energy_fn(L: int, J: float):
    N = L * L
    bonds = build_bonds(L)
    bi = jnp.asarray(bonds[:, 0], dtype=jnp.int32)
    bj = jnp.asarray(bonds[:, 1], dtype=jnp.int32)
    n_bonds = len(bonds)
    lo = np.minimum(bonds[:, 0], bonds[:, 1])
    hi = np.maximum(bonds[:, 0], bonds[:, 1])
    between = np.zeros((n_bonds, N), dtype=np.int32)
    for b in range(n_bonds):
        between[b, lo[b] + 1 : hi[b]] = 1
    between_j = jnp.asarray(between, dtype=jnp.int32)

    def local_energy_one(apply_fn, params, x_one):
        lp0 = apply_fn(params, x_one)
        nd = x_one[:N]
        nu = x_one[N:]
        nt = nu + nd
        sz = 0.5 * (nu - nd)
        e_diag = J * jnp.sum(sz[bi] * sz[bj] - 0.25 * nt[bi] * nt[bj])

        n_bet_dn = jnp.dot(between_j, nd)
        n_bet_up = jnp.dot(between_j, nu)
        sgn_dn = jnp.where((n_bet_dn % 2) == 1, -1.0, 1.0)
        sgn_up = jnp.where((n_bet_up % 2) == 1, -1.0, 1.0)

        is_exch = (nu[bi] * nd[bj] + nd[bi] * nu[bj]) > 0.5
        is_hop_up = (nu[bi] * (1.0 - nt[bj]) + nu[bj] * (1.0 - nt[bi])) > 0.5
        is_hop_dn = (nd[bi] * (1.0 - nt[bj]) + nd[bj] * (1.0 - nt[bi])) > 0.5
        active = is_exch | is_hop_up | is_hop_dn

        def swap_bond(k):
            i, j = bi[k], bj[k]
            return (x_one.at[i].set(nd[j]).at[j].set(nd[i])
                         .at[N + i].set(nu[j]).at[N + j].set(nu[i]))

        x_swapped = jax.vmap(swap_bond)(jnp.arange(n_bonds))
        lp_swapped = apply_fn(params, x_swapped)
        ratio = jnp.exp(lp_swapped - lp0)

        mel = jnp.where(is_exch, -0.5 * J * sgn_up * sgn_dn,
              jnp.where(is_hop_up, -1.0 * sgn_up,
              jnp.where(is_hop_dn, -1.0 * sgn_dn, 0.0)))
        e_off = jnp.sum(jnp.where(active, mel * ratio, 0.0))
        return (e_diag + e_off).real

    return local_energy_one

def make_kernel(model, inst):
    L = int(round(inst["n_sites"] ** 0.5))
    J = float(inst["params"]["J"])
    eloc_one = make_local_energy_fn(L, J)
    eloc_batch = jax.jit(jax.vmap(lambda vars_, x: eloc_one(model.apply, vars_, x), in_axes=(None, 0)))
    def kernel(variables, x):
        return eloc_batch(variables, jnp.asarray(x, dtype=jnp.float64))
    return kernel

def make_sampler(L: int, apply_fn):
    N = L * L
    bonds = build_bonds(L)
    bi = jnp.asarray(bonds[:, 0], dtype=jnp.int32)
    bj = jnp.asarray(bonds[:, 1], dtype=jnp.int32)
    n_bonds = len(bonds)

    def step_chains(params, x, lp, key):
        C = x.shape[0]
        k1, k2, k3, k4 = jax.random.split(key, 4)
        use_rand = jax.random.uniform(k1, (C,)) < 0.25
        b_idx = jax.random.randint(k2, (C,), 0, n_bonds)
        r_i = jax.random.randint(k3, (C,), 0, N)
        r_j = (r_i + jax.random.randint(k3, (C,), 1, N)) % N
        si = jnp.where(use_rand, r_i, bi[b_idx])
        sj = jnp.where(use_rand, r_j, bj[b_idx])

        def propose(xc, i, j):
            di, dj = xc[i], xc[j]
            ui, uj = xc[N + i], xc[N + j]
            return (xc.at[i].set(dj).at[j].set(di)
                      .at[N + i].set(uj).at[N + j].set(ui))

        x_prop = jax.vmap(propose)(x, si, sj)
        lp_prop = apply_fn(params, x_prop)
        log_acc = 2.0 * (lp_prop.real - lp.real)
        u = jnp.log(jax.random.uniform(k4, (C,), minval=1e-15, maxval=1.0))
        acc = u < log_acc
        return jnp.where(acc[:, None], x_prop, x), jnp.where(acc, lp_prop, lp), jnp.mean(acc.astype(jnp.float64))

    def sweep(params, x, lp, key, n_steps: int):
        def body(carry, k):
            xc, lpc, acc_sum = carry
            xc, lpc, a = step_chains(params, xc, lpc, k)
            return (xc, lpc, acc_sum + a), None
        keys = jax.random.split(key, n_steps)
        (x, lp, acc_sum), _ = jax.lax.scan(body, (x, lp, 0.0), keys)
        return x, lp, acc_sum / n_steps

    return jax.jit(sweep, static_argnums=(4,))

def init_chains(rng, N: int, n_up: int, n_dn: int, n_chains: int):
    x = np.zeros((n_chains, 2 * N), dtype=np.float64)
    for c in range(n_chains):
        perm = rng.permutation(N)
        x[c, perm[:n_dn]] = 1.0
        x[c, N + perm[n_dn : n_dn + n_up]] = 1.0
    return jnp.asarray(x, dtype=jnp.float64)

def save_ckpt(ckpt_dir: pathlib.Path, *, theta, best_theta, best_e, step, x, key,
              eval_blocks_e, eval_blocks_n, seed, wall_s):
    ckpt_dir.mkdir(parents=True, exist_ok=True)
    tmp_npz = ckpt_dir / "state.tmp.npz"
    dst_npz = ckpt_dir / "state.npz"
    np.savez(
        tmp_npz,
        theta=np.asarray(theta, dtype=np.float64),
        best_theta=np.asarray(best_theta, dtype=np.float64),
        best_e=np.array([best_e], dtype=np.float64),
        step=np.array([step], dtype=np.int64),
        x=np.asarray(x, dtype=np.float64),
        key=np.asarray(jax.random.key_data(key)),
        eval_blocks_e=np.asarray(eval_blocks_e, dtype=np.float64),
        eval_blocks_n=np.asarray(eval_blocks_n, dtype=np.int64),
    )
    os.replace(tmp_npz, dst_npz)
    meta = {
        "seed": int(seed),
        "step": int(step),
        "best_e": float(best_e),
        "eval_block_count": int(len(eval_blocks_e)),
        "eval_total_samples": int(np.sum(eval_blocks_n)) if len(eval_blocks_n) else 0,
        "wall_s": round(float(wall_s), 2),
    }
    tmp_meta = ckpt_dir / "meta.tmp.json"
    dst_meta = ckpt_dir / "meta.json"
    tmp_meta.write_text(json.dumps(meta, indent=2))
    os.replace(tmp_meta, dst_meta)

def load_ckpt(ckpt_dir: pathlib.Path):
    dst_npz = ckpt_dir / "state.npz"
    if not dst_npz.exists():
        return None
    d = np.load(dst_npz)
    return {
        "theta": jnp.asarray(d["theta"], dtype=jnp.float64),
        "best_theta": np.asarray(d["best_theta"], dtype=np.float64),
        "best_e": float(d["best_e"][0]),
        "step": int(d["step"][0]),
        "x": jnp.asarray(d["x"], dtype=jnp.float64),
        "key": jax.random.wrap_key_data(d["key"]),
        "eval_blocks_e": list(d["eval_blocks_e"].tolist()),
        "eval_blocks_n": list(d["eval_blocks_n"].tolist()),
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--instance", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--steps", type=int, default=120)
    ap.add_argument("--n-chains", type=int, default=64)
    ap.add_argument("--samples-per-step", type=int, default=512)
    ap.add_argument("--eval-blocks", type=int, default=64)
    ap.add_argument("--lr", type=float, default=0.06)
    ap.add_argument("--diag-shift", type=float, default=2e-2)
    ap.add_argument("--mu", type=float, default=-0.25)
    ap.add_argument("--delta-d", type=float, default=0.55)
    ap.add_argument("--seed", type=int, default=21)
    ap.add_argument("--max-wall-s", type=float, default=2400.0)
    args = ap.parse_args()

    inst = json.loads(pathlib.Path(args.instance).read_text())
    N = int(inst["n_sites"])
    L = int(round(N ** 0.5))
    J = float(inst["params"]["J"])
    n_up = int(inst["params"]["N_up"])
    n_dn = int(inst["params"]["N_dn"])
    model = build_model(inst)

    out_dir = pathlib.Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ckpt_dir = out_dir / "ckpt"

    dummy = np.zeros((1, 2 * N), dtype=np.float64)
    dummy[0, :n_dn] = 1.0
    dummy[0, N + n_dn : N + n_dn + n_up] = 1.0
    init_vars = model.init(jax.random.PRNGKey(args.seed), dummy)
    p_init = dict(init_vars["params"])
    p_init["f_trans"] = jnp.asarray(init_dwave_fvec(L, mu=args.mu, delta_d=args.delta_d), dtype=jnp.float64)
    f_af0 = np.zeros(N, dtype=np.float64)
    f_af0[0] = 0.08
    p_init["f_af"] = jnp.asarray(f_af0, dtype=jnp.float64)
    init_vars = {"params": p_init}

    leaves, treedef = jax.tree_util.tree_flatten(init_vars)
    shapes = [l.shape for l in leaves]
    sizes = [l.size for l in leaves]
    offsets = np.cumsum([0] + sizes)
    n_params = int(offsets[-1])

    def unpack(th):
        arrs = [th[offsets[i]:offsets[i+1]].reshape(shapes[i]) for i in range(len(sizes))]
        return jax.tree_util.tree_unflatten(treedef, arrs)

    def pack(v):
        ls, _ = jax.tree_util.tree_flatten(v)
        return jnp.concatenate([l.ravel() for l in ls])

    eloc_one = make_local_energy_fn(L, J)
    eloc_batch = jax.jit(jax.vmap(lambda vars_, x: eloc_one(model.apply, vars_, x), in_axes=(None, 0)))

    def lp_re(th, x_one):
        return model.apply(unpack(th), x_one).real

    grad_chunk = jax.jit(jax.vmap(jax.grad(lp_re, argnums=0), in_axes=(None, 0)))
    sweep_fn = make_sampler(L, model.apply)

    ck = load_ckpt(ckpt_dir)
    if ck is not None:
        theta = ck["theta"]
        best_theta = ck["best_theta"]
        best_e = ck["best_e"]
        start_step = ck["step"]
        x = ck["x"]
        key = ck["key"]
        eval_blocks_e = ck["eval_blocks_e"]
        eval_blocks_n = ck["eval_blocks_n"]
        print(f"Resumed from {ckpt_dir} at step={start_step}, best_e={best_e:.6f}", flush=True)
    else:
        theta = pack(init_vars)
        best_theta = np.asarray(theta)
        best_e = 1e9
        start_step = 0
        rng = np.random.default_rng(args.seed)
        x = init_chains(rng, N, n_up, n_dn, args.n_chains)
        key = jax.random.PRNGKey(args.seed)
        eval_blocks_e = []
        eval_blocks_n = []
        variables = unpack(theta)
        lp = model.apply(variables, x)
        key, k = jax.random.split(key)
        x, lp, _ = sweep_fn(variables, x, lp, k, 200)

    n_blocks = max(1, args.samples_per_step // args.n_chains)
    t0 = time.time()
    last_ckpt_t = t0

    print(f"Running AGP+AF+Stripe+3body SR on {inst['instance_id']} (N={N}, n_up={n_up}, n_dn={n_dn}, J={J}, P={n_params})", flush=True)

    for step in range(start_step, args.steps):
        if time.time() - t0 > args.max_wall_s:
            save_ckpt(ckpt_dir, theta=theta, best_theta=best_theta, best_e=best_e, step=step,
                      x=x, key=key, eval_blocks_e=eval_blocks_e, eval_blocks_n=eval_blocks_n,
                      seed=args.seed, wall_s=time.time()-t0)
            print(f"Wall-time cap hit at step {step}; checkpoint saved.", flush=True)
            return

        variables = unpack(theta)
        lp = model.apply(variables, x)
        el_list, o_list = [], []
        acc_tot = 0.0
        for _ in range(n_blocks):
            key, k = jax.random.split(key)
            x, lp, a = sweep_fn(variables, x, lp, k, 32)
            el_list.append(eloc_batch(variables, x))
            o_list.append(grad_chunk(theta, x))
            acc_tot += float(a)
        E_loc = jnp.concatenate(el_list, axis=0)
        O = jnp.concatenate(o_list, axis=0)

        e_mean = float(jnp.mean(E_loc))
        e_std = float(jnp.std(E_loc))
        e_ps = e_mean / N
        se_ps = (e_std / math.sqrt(len(E_loc))) / N

        if e_ps < best_e:
            best_e = e_ps
            best_theta = np.asarray(theta)

        med = jnp.median(E_loc)
        mad = jnp.median(jnp.abs(E_loc - med)) + 1e-6
        E_clip = jnp.clip(E_loc, med - 10.0 * mad, med + 10.0 * mad)

        dE = E_clip - jnp.mean(E_clip)
        dO = O - jnp.mean(O, axis=0, keepdims=True)
        S_mat = (dO.T @ dO) / len(E_loc)
        F_vec = (dO.T @ dE) / len(E_loc)

        shift = args.diag_shift * (0.985 ** step)
        S_reg = S_mat + (shift + 5e-4) * jnp.eye(n_params)
        delta = jnp.linalg.solve(S_reg, F_vec)
        dnorm = float(jnp.linalg.norm(delta))
        step_lr = args.lr * (0.99 ** step)
        if dnorm * step_lr > 0.25:
            step_lr = 0.25 / dnorm
        theta = theta - step_lr * delta

        v_tmp = unpack(theta)
        f_scale = jnp.std(v_tmp["params"]["f_trans"]) + 1e-12
        v_tmp["params"]["f_trans"] = v_tmp["params"]["f_trans"] / f_scale
        v_tmp["params"]["f_af"] = v_tmp["params"]["f_af"] / f_scale
        v_tmp["params"]["f_stripe"] = v_tmp["params"]["f_stripe"] / f_scale
        v_tmp["params"]["v_hole"] = v_tmp["params"]["v_hole"].at[0].set(0.0)
        v_tmp["params"]["v_spin"] = v_tmp["params"]["v_spin"].at[0].set(0.0)
        theta = pack(v_tmp)

        if step % 10 == 0 or step == args.steps - 1:
            print(f"step={step:3d} E/N={e_ps:.6f} ± {se_ps:.6f} std/N={e_std/N:.5f} acc={acc_tot/n_blocks:.3f} |d|={dnorm:.3f} t={time.time()-t0:.1f}s", flush=True)

        if (step + 1) % 20 == 0 or (time.time() - last_ckpt_t) >= 300.0:
            save_ckpt(ckpt_dir, theta=theta, best_theta=best_theta, best_e=best_e, step=step+1,
                      x=x, key=key, eval_blocks_e=eval_blocks_e, eval_blocks_n=eval_blocks_n,
                      seed=args.seed, wall_s=time.time()-t0)
            last_ckpt_t = time.time()

    best_vars = unpack(jnp.asarray(best_theta))
    lp = model.apply(best_vars, x)
    if len(eval_blocks_e) == 0:
        key, k = jax.random.split(key)
        x, lp, _ = sweep_fn(best_vars, x, lp, k, 200)

    while len(eval_blocks_e) < args.eval_blocks:
        key, k = jax.random.split(key)
        x, lp, _ = sweep_fn(best_vars, x, lp, k, 32)
        el = np.asarray(eloc_batch(best_vars, x))
        eval_blocks_e.append(float(np.mean(el) / N))
        eval_blocks_n.append(int(len(el)))
        if len(eval_blocks_e) % 16 == 0 or len(eval_blocks_e) == args.eval_blocks:
            save_ckpt(ckpt_dir, theta=theta, best_theta=best_theta, best_e=best_e, step=args.steps,
                      x=x, key=key, eval_blocks_e=eval_blocks_e, eval_blocks_n=eval_blocks_n,
                      seed=args.seed, wall_s=time.time()-t0)

    bm = np.asarray(eval_blocks_e, dtype=np.float64)
    e_final = float(np.mean(bm))
    se_final = float(np.std(bm, ddof=1) / math.sqrt(len(bm)))
    total_samples = int(np.sum(eval_blocks_n))
    print(f"FINAL EVAL ({total_samples} samples, {len(bm)} blocks): E/N = {e_final:.6f} ± {se_final:.6f}", flush=True)

    ckpt_path = out_dir / "state.msgpack"
    ckpt_path.write_bytes(serialization.to_bytes(best_vars))
    (out_dir / "summary.json").write_text(json.dumps({
        "instance_id": inst["instance_id"],
        "e_per_site": e_final,
        "se_per_site": se_final,
        "n_blocks": int(len(bm)),
        "n_samples": total_samples,
        "n_params": n_params,
        "wall_s": round(time.time() - t0, 2),
    }, indent=2))
    print(f"Saved checkpoint to {ckpt_path}", flush=True)

if __name__ == "__main__":
    main()
