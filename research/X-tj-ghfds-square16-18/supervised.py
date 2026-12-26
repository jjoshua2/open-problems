"""Supervised fit of G-HFDS to the exact ground state: stochastic gradient ascent on log overlap^2,
samples drawn from |gs|^2 and from |psi|^2. Tests expressivity separately from VMC optimization."""
import os
os.environ.setdefault("JAX_PLATFORMS", "cpu")
import sys, time, argparse
import numpy as np
import jax, jax.numpy as jnp
import tj_common as T
import ghfds as G

ap = argparse.ArgumentParser()
ap.add_argument("--nh", type=int, default=8)
ap.add_argument("--width", type=int, default=48)
ap.add_argument("--steps", type=int, default=3000)
ap.add_argument("--lr", type=float, default=0.02)
ap.add_argument("--ns", type=int, default=2048)
ap.add_argument("--tag", default="sup")
ap.add_argument("--init", default="")
ap.add_argument("--minutes", type=float, default=8)
a = ap.parse_args()
name = "square_16_O_h2_J0.4"
inst = T.load_instance(name)
cl, pp = T.cluster_and_bonds(inst)
n, nu, nd = 16, 7, 7
states = np.load("states_16.npy")
gs = np.load("gs_16.npy")
import scipy.sparse as sp
Hm = sp.load_npz("H_16.npz")
w, v, h = T.free_orbitals(inst, cl)
nh = a.nh
p = G.init_params(jax.random.PRNGKey(0), n, nu, nd, nh, a.width, v[:, :nu], v[:, :nd], scale=1e-2)
f1, fb = G.make_logpsi(n, nu, nd, nh)
if a.init:
    d = np.load(a.init)
    leaves0, td0 = jax.tree.flatten(p)
    p = jax.tree.unflatten(td0, [jnp.asarray(d[f"p{i}"]) for i in range(len(leaves0))])
    print("init from", a.init, flush=True)
sgn_gs = np.sign(gs)
ab_gs = np.abs(gs)

def all_psi(p):
    z = np.concatenate([np.asarray(fb(p, states[s:s + 16384])) for s in range(0, len(states), 16384)])
    return np.exp(z.real - z.real.max()) * np.real(np.exp(1j * z.imag))

def report(p):
    psi = all_psi(p)
    nrm = psi @ psi
    ov = (psi @ gs) ** 2 / nrm
    E = psi @ Hm @ psi / nrm
    return ov, E

grad_one = jax.grad(lambda p, x: f1(p, x).real)
grads_b = jax.jit(jax.vmap(grad_one, in_axes=(None, 0)))

def flat_grads(p, X):
    g = grads_b(p, X)
    gl = jax.tree.leaves(g)
    return np.concatenate([np.asarray(gg).reshape(len(X), -1) for gg in gl], axis=1)

rng = np.random.default_rng(0)
pg = gs ** 2 / (gs @ gs)
t0 = time.time()
leaves = jax.tree.leaves(p)
m = [np.zeros_like(np.asarray(l)) for l in leaves]
vv = [np.zeros_like(np.asarray(l)) for l in leaves]
best = -1
for step in range(1, a.steps + 1):
    psi = all_psi(p)
    pp_ = psi ** 2 / (psi @ psi)
    ig = rng.choice(len(gs), a.ns, p=pg)
    ip = rng.choice(len(gs), a.ns, p=pp_)
    # d/dtheta log <gs|psi>^2 = 2 ( <O>_gs_weighted_by_sign - <O>_psi )
    # weight samples from |gs|^2 by sign(gs)*sign(psi) / |...|? Use ratio.
    # <gs|psi> = sum gs psi. d log overlap^2 = 2 * sum gs psi O / sum gs psi
    # sample from |gs psi|? Simpler: gradient = 2/ <gs|psi> * E_{x~|gs|^2}[ sign(gs) psi / |gs|^2 * ... ] unstable.
    # Use: d/dtheta <gs|psi> = sum_x gs(x) psi(x) O(x).
    # Estimate with samples from |gs|^2: sum_x gs psi O = E_{|gs|^2}[ psi/gs * O ] * ||gs||^2, psi/gs = psi*gs/gs^2.
    Og = flat_grads(p, states[ig])
    Op = flat_grads(p, states[ip])
    ratio = psi[ig] / gs[ig]
    num = np.mean(ratio[:, None] * Og, axis=0) * (gs @ gs)
    den = psi @ gs
    g_ov = num / den                      # d log|<gs|psi>|
    g_norm = np.mean(Op, axis=0)          # d log ||psi||
    grad = 2 * (g_ov - g_norm)
    # Adam ascent
    new = []
    k = 0
    for i, l in enumerate(leaves):
        sz = l.size
        gi = grad[k:k + sz].reshape(l.shape)
        k += sz
        m[i] = 0.9 * m[i] + 0.1 * gi
        vv[i] = 0.999 * vv[i] + 0.001 * gi ** 2
        mh = m[i] / (1 - 0.9 ** step)
        vh = vv[i] / (1 - 0.999 ** step)
        new.append(jnp.asarray(np.asarray(l) + a.lr * mh / (np.sqrt(vh) + 1e-8)))
    p = jax.tree.unflatten(jax.tree.structure(p), new)
    leaves = jax.tree.leaves(p)
    if step % 5 == 0 or step == 1:
        ov, E = report(p)
        print(f"step {step} overlap2 {ov:.6f} E {E:.8f} t {time.time()-t0:.0f}s", flush=True)
        if ov > best:
            best = ov
            np.savez(f"ckpt_{a.tag}.npz", step=step, **{f"p{i}": np.asarray(l) for i, l in enumerate(leaves)})
    if (time.time() - t0) / 60 > a.minutes:
        break
print("done", flush=True)
