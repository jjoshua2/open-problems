# SPDX-License-Identifier: Apache-2.0
"""Offline checkpoint and reference config preparation; no sampling."""
import json
import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from state import bank, build, load_params
with open("instance.json") as f: instance=json.load(f)
with open("reference.json") as f: rec=json.load(f)
st,n,d=bank()
np.savez("params.npz",num=n,den=d)
x=np.array([v["x"] for v in rec["configs"]],dtype=np.float64)
lp=np.array([complex(*v["logpsi"]) for v in rec["configs"]],dtype=np.complex128)
np.savez("cfg.npz",x=x,logpsi=lp)
apply=build(instance)
params=load_params("params.npz")
out=np.asarray(jax.jit(apply)(params,jnp.asarray(x)))
np.testing.assert_allclose(out,lp,rtol=0,atol=1e-10)
def logabs(y): return jnp.real(apply(params,y[None,:])[0])
grad=jax.jit(jax.grad(logabs))
hess=jax.jit(jax.hessian(logabs))
for i,xx in enumerate(x):
    y=jnp.asarray(xx)
    g=np.asarray(grad(y));h=np.asarray(hess(y))
    t=-.5*(np.trace(h)+g@g)
    np.testing.assert_allclose(t,rec["configs"][i]["T"],rtol=1e-7,atol=1e-7)
for spin in (0,3):
    y=x[0].reshape(6,3).copy()
    y[[spin,spin+1]]=y[[spin+1,spin]]
    q=np.asarray(apply(params,jnp.asarray(y.reshape(1,18))))[0]
    np.testing.assert_allclose(q.real,out[0].real,atol=1e-10)
    np.testing.assert_allclose(np.exp(1j*(q.imag-out[0].imag)),-1,atol=1e-10)
    y[spin]=y[spin+1]
    q=np.asarray(apply(params,jnp.asarray(y.reshape(1,18))))[0]
    assert np.isneginf(q.real)
print("fixed-configuration JAX checks passed; no verifier measurement")
