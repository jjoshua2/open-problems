"""Compare the packaged state with the pinned state of commit 00423fe and with the reference C++ code.

python compare_states.py [CONFIGS.npz]   also writes configurations for the verifier's `op_verify.py logpsi-check`.
"""
import sys
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from native import *
import pinned

pk = pinned.packaged()
par = {k: jnp.asarray(v) for k, v in np.load(pinned.CHECKPOINT).items()}
lib, p, c = load()
x = draw(lib, p, 911, 8, 4, 1500, 40)[:, :, 7:].reshape(-1, N * D)
x = np.concatenate([x, np.random.default_rng(5).uniform(0, np.sqrt(np.pi * N), (32, N * D))])
ref = evaluate(lib, p, x)
X = jnp.asarray(x * RS)
s0, l0 = jax.jit(jax.vmap(pinned.crowding().make_crowd(114, xp=jnp)))(X)
apply = pk.build({"model": "HEG2D", "lattice": "square", "params": {"N_up": 57, "N_dn": 57, "rs": 30}})
s1, l1 = jax.jit(apply)(par, X)
g = np.array(jax.jit(jax.vmap(jax.grad(lambda q: pk.single(par, q)[1])))(X)) * RS
print("configurations", len(x), "(32 sampled, 32 uniform random)")
print("log|psi| against pinned state", float(jnp.abs(l1 - l0).max()), "signs equal", bool((s0 == s1).all()))
print("log|psi| against C++", float(np.abs(l1 - ref[:, 0]).max()), "signs equal", bool((np.array(s1) == ref[:, 2]).all()))
print("gradient against C++", float(np.abs(g - ref[:, 3:]).max()), "largest gradient", float(np.abs(g).max()))
if len(sys.argv) > 1:      # reference values come from the C++ code
    np.savez(sys.argv[1], x=np.array(X), logpsi=ref[:, 0] + 1j * np.pi * (ref[:, 2] < 0))
