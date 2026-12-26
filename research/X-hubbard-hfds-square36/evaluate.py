"""Independent evaluation of a trained HFDS checkpoint: fresh chains, long sampling, blocking error.
Usage: evaluate.py <instance json> <ckpt.npz> --seed S --samples N [--nh ..] [--width ..]
Also reports the plain free-fermion Slater determinant (nh hidden rows set to identity, C = 0) if --slater.
"""
import os
os.environ.setdefault("JAX_PLATFORMS", "cpu")
import sys, json, argparse, time
import numpy as np
import jax
import jax.numpy as jnp

sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
from qrec_verify import hamiltonians as Hm
from qrec_verify import instance as I
import hfds as G

ap = argparse.ArgumentParser()
ap.add_argument("inst"); ap.add_argument("ckpt")
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--chains", type=int, default=512)
ap.add_argument("--burn", type=int, default=30)
ap.add_argument("--samples", type=int, default=40, help="recorded sweeps")
ap.add_argument("--nh", type=int, default=8)
ap.add_argument("--slater", action="store_true")
ap.add_argument("--out", default="")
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

d = np.load(a.ckpt)
params = {k[2:]: jnp.asarray(d[k]) for k in d.files if k.startswith("p_")}
if a.slater:
    for k in list(params):
        if k not in ("orb_up", "orb_dn"):
            params[k] = jnp.zeros_like(params[k])
    _, ou = G.plane_wave_orbitals(lx, ly, nu, axes)
    _, od = G.plane_wave_orbitals(lx, ly, nd, axes)
    params["orb_up"] = jnp.asarray(ou); params["orb_dn"] = jnp.asarray(od)
nh = params["C_up"].shape[1]
f1, fb = G.make_logpsi(n, nu, nd, nh)
rng = np.random.default_rng(a.seed)


def rand_configs(k):
    out = []
    for _ in range(k):
        dn = np.zeros(n, dtype=np.int8); dn[rng.choice(n, nd, replace=False)] = 1
        up = np.zeros(n, dtype=np.int8); up[rng.choice(n, nu, replace=False)] = 1
        out.append(np.concatenate([dn, up]))
    return np.array(out)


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
    keys = jax.random.split(key, n)
    (X, acc), _ = jax.lax.scan(one_move, (X, 0.0), keys)
    return X, acc


@jax.jit
def eloc_batch(params, X):
    outs = []
    for i in range(0, X.shape[0], 16):
        Xc = X[i:i + 16]
        xp, mels = H.get_conn_padded(Xc)
        B, M, D = xp.shape
        lp0 = fb(params, xp[:, 0])
        lpk = fb(params, xp.reshape(B * M, D)).reshape(B, M)
        outs.append(jnp.sum(mels * jnp.exp(lpk - lp0[:, None]), axis=1))
    return jnp.concatenate(outs)


X = jnp.asarray(rand_configs(a.chains))
key = jax.random.PRNGKey(a.seed + 99)
t0 = time.time()
accs = []
for b in range(a.burn):
    key, k1 = jax.random.split(key)
    X, acc = sweep(params, X, k1)
    accs.append(float(acc))
blocks = []
maximag = 0.0
for s in range(a.samples):
    key, k1 = jax.random.split(key)
    X, acc = sweep(params, X, k1)
    accs.append(float(acc))
    e = np.asarray(eloc_batch(params, X))
    maximag = max(maximag, float(np.abs(e.imag).max()))
    blocks.append(e.real)
blocks = np.array(blocks)            # (samples, chains)
bm = blocks.mean(1)
mean = bm.mean()
# blocking analysis
errs = {}
nb = len(bm)
for bs in (1, 2, 4, 8):
    m = nb // bs
    bb = bm[:m * bs].reshape(m, bs).mean(1)
    errs[bs] = bb.std(ddof=1) / np.sqrt(m)
err = max(errs.values())
res = dict(instance=inst["instance_id"], ckpt=a.ckpt, seed=a.seed, slater=a.slater, nh=int(nh),
           chains=a.chains, recorded_sweeps=a.samples, n_samples=int(blocks.size),
           energy_total=float(mean), err_blocking=float(err), errs={str(k): float(v) for k, v in errs.items()},
           energy_per_site=float(mean / n), err_per_site=float(err / n),
           variance=float(blocks.var()), max_imag=maximag, acc=float(np.mean(accs)), seconds=time.time() - t0)
print(json.dumps(res), flush=True)
if a.out:
    np.save(a.out, blocks)
    json.dump(res, open(a.out + ".json", "w"), indent=1)
