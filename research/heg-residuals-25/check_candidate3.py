"""Independent differentiation of the frozen 3D correction and symmetry tests."""
import json
from pathlib import Path
import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from candidate3 import correction, build, base_build
from closure3 import tilt, L
from modes import modes

spec = json.loads(Path("closure3-frozen.json").read_text())
x = np.load("51/510255.npz")["x"][::2,100]
u, g, lap = tilt(x,spec)
def f(z):
    return correction(z[None,:])[0]
@jax.jit
@jax.vmap
def check(z):
    return f(z),jax.grad(f)(z),jnp.trace(jax.hessian(f)(z))
actual = check(jnp.array(x))
diff = [float(np.max(abs(a-b))) for a,b in zip(actual,(u,g,lap))]
assert max(diff)<1e-10
inst = json.loads(Path("51/qmbl.json").read_text())
p = dict(np.load("51/params.npz"))
s,base = base_build(inst)(p, jnp.array(x))
t,new = build(inst)(p,jnp.array(x))
assert np.array_equal(s,t)
np.testing.assert_allclose(new-base,u,rtol=0,atol=1e-11)
r = x.reshape(-1,14,3)
for z in [r[:,[1,0]+list(range(2,14))],r[:,:,::-1],r*[1,-1,1],(r+[5.,13.,17.])%L,r+np.eye(14,3)*L]:
    np.testing.assert_allclose(correction(jnp.array(z.reshape(-1,42))),u,rtol=0,atol=1e-11)
assert np.all(abs(correction(jnp.zeros((2,42))))<=1.)
out = dict(configurations=len(x),max_errors=dict(value=diff[0],gradient=diff[1],laplacian=diff[2]),
           sign_unchanged=True,translation=True,permutation=True,reflection=True,axis_exchange=True,periodic=True)
Path("check-candidate3.json").write_text(json.dumps(out,indent=2)+"\n")
print(out)
