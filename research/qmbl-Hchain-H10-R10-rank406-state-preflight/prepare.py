# SPDX-License-Identifier: Apache-2.0
"""Prepare frozen proof-ray checkpoint and reference arrays; no sampling."""
import json
import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from state import bank, build, load_params
with open("instance.json") as f: instance=json.load(f)
n=int(instance["n_sites"]);m=n//2
with open("reference.json") as f: rec=json.load(f)
assert rec["n"]==n
st,num,den=bank(n)
np.savez("params.npz",n=np.array(n,dtype=np.int64),num=num,den=den)
x=np.array([v["x"] for v in rec["configs"]],dtype=np.float64)
lp=np.array([complex(*v["logpsi"]) for v in rec["configs"]],dtype=np.complex128)
np.savez("cfg.npz",x=x,logpsi=lp)
apply=build(instance);params=load_params("params.npz")
out=np.asarray(jax.jit(apply)(params,jnp.asarray(x)))
np.testing.assert_allclose(out,lp,rtol=0,atol=1e-8)
def logabs(y): return jnp.real(apply(params,y[None,:])[0])
grad=jax.jit(jax.grad(logabs)); hess=jax.jit(jax.hessian(logabs))
for i,xx in enumerate(x):
    y=jnp.asarray(xx);g=np.asarray(grad(y));h=np.asarray(hess(y))
    t=-.5*(np.trace(h)+g@g)
    np.testing.assert_allclose(t,rec["configs"][i]["T"],rtol=1e-6,atol=1e-6)
for off in (0,m):
    y=x[0].reshape(n,3).copy();y[[off,off+1]]=y[[off+1,off]]
    q=np.asarray(apply(params,jnp.asarray(y.reshape(1,3*n))))[0]
    np.testing.assert_allclose(q.real,out[0].real,atol=1e-8)
    np.testing.assert_allclose(np.exp(1j*(q.imag-out[0].imag)),-1,atol=1e-8)
    y[off]=y[off+1]
    q=np.asarray(apply(params,jnp.asarray(y.reshape(1,3*n))))[0]
    assert np.isneginf(q.real)
print("fixed-configuration JAX checks passed; no verifier measurement")
