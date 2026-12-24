import numpy as np, jax.numpy as jnp, bcc27 as b
C = b.Cell(30.); P = b.init(C)
rng = np.random.default_rng(3); x = rng.random((27,3)) @ C.A
dirn = np.array([0.3,-0.5,0.81]); dirn/=np.linalg.norm(dirn)
for rr in [1e-4, 1e-3, 0.01, 0.05]:
    xa=x.copy(); xa[1]=x[0]+rr*dirn
    f=(xa[1]-xa[0])@C.Ainv; ds=(np.sin(2*np.pi*f)/(2*np.pi))@C.A
    print(rr, 'dist', np.linalg.norm(xa[1]-xa[0]), 'smooth', np.linalg.norm(ds))
for eps in [1e-5]:
  for rr in [1e-4, 0.01]:
    xa=x.copy(); xa[1]=x[0]+rr*dirn; xb=x.copy(); xb[1]=x[0]+(rr+eps)*dirn
    U=lambda xx: float(b.logU(C,P,jnp.asarray(xx)))
    print('slope at',rr,(U(xb)-U(xa))/eps)
# determinant part slope? log|psi| total
