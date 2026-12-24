import numpy as np, jax.numpy as jnp, bcc27 as b
C = b.Cell(30.); P = b.init(C)
R = jnp.linspace(1e-4, 0.01, 3)
print(b.cusp_pair(C,P,R), b.B_CUSP)
print(np.gradient(np.asarray(b.cusp_pair(C,P,jnp.linspace(1e-5, 2e-5, 3))), 0.5e-5))
