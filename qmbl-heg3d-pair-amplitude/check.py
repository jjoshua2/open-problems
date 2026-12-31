"""state.py against the C++ engine and against plain automatic differentiation, at random positions.
usage: check.py lattice N_up N_dn rs params.npz params.txt 24,24,6,6,3,4 (the ranges of the engine, 4,4 at the end: with lifts of like spins)"""
import os, pathlib, subprocess, sys
import jax, jax.numpy as jnp, numpy as np
jax.config.update("jax_enable_x64", True)
import state

lattice, nu, nd, rs, npz, txt, ranges = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), sys.argv[5], sys.argv[6], sys.argv[7].split(",", 5)
N = nu + nd; L = (4 * np.pi * N * dict(sc=1, bcc=2, fcc=4)[lattice] / 3)**(1 / 3); q = dict(np.load(npz)); x = np.random.default_rng(1).random((32, 3 * N)) * L * 1.7
instance = dict(model="HEG3D", lattice=lattice, params=dict(N=N, N_up=nu, N_dn=nd, rs=rs)); f = state.build(instance); s, l = map(np.array, f(q, x * rs))
engine = os.environ.get("ENGINE") or pathlib.Path(__file__).resolve().parent.parent / "research/gas-pair-amplitude/engine/value"
o = subprocess.run([engine, lattice, str(nu), str(nd), str(rs), *ranges, txt], input="\n".join(" ".join("%.17g" % a for a in r) for r in x), capture_output=True, text=True).stdout.split()
o = np.array(o, float).reshape(-1, 4); d = np.abs(l - o[:, 0] - np.median(l - o[:, 0]))                                       # the engine interpolates next to a zero of a determinant
print("ln psi against the engine: median deviation %.1e, largest %.1e; signs equal up to one global: %s" % (np.median(d), d.max(), len(set(s * o[:, 1])) == 1))


def slopes(f):
    one = lambda y: f(q, y[None])[1][0]; grad = jax.grad(one)
    return jax.jit(jax.vmap(lambda y: (grad(y), jax.lax.map(lambda e: jax.jvp(grad, (y,), (e,))[1] @ e, jnp.eye(3 * N)).sum())))(x[:4] * rs)


(g, h), (g0, h0) = slopes(f), slopes(state.build(instance, rule=False))
print("derivative rule against plain automatic differentiation: gradient %.1e of %.1e, Laplacian %.1e of %.1e" % tuple(np.abs(np.array(a)).max() for a in (g - g0, g0, h - h0, h0)))
