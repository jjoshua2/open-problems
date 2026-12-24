import sys; sys.path.insert(0,'.')
import numpy as np, crys64 as c, crys64_3b as c3, jax, jax.numpy as jnp
C = c3.setup(c.Cell(125.0))
for f in sys.argv[1:]:
    z = np.load(f); th = jnp.asarray(z["th"]); X = z["x"]; P = c3.unflatten3(th)
    loc = c3.make_local3(C)
    E = np.concatenate([np.asarray(jax.jit(jax.vmap(lambda q: loc(P, q)[0]))(jnp.asarray(X[i:i+4]))) for i in range(0, len(X), 4)]) * 1e6 / 64
    print(f, "rounds", int(z["rounds"]), "walkers", len(X), "E %.2f +- %.2f (walker SE) sd %.1f" % (E.mean(), E.std(ddof=1)/np.sqrt(len(E)), E.std()))
