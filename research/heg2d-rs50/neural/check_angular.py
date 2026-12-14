# SPDX-License-Identifier: Apache-2.0
"""Compare final angular state to JAX derivatives of the complete wave function."""
import angular as ang
import joint
import json
import numpy as np
import jax
jax.config.update("jax_enable_x64",True)
import jax.numpy as j
from state_angular import build
from pathlib import Path

fn = build(json.loads(Path("../instance.json").read_text()))
import sys
combined = "--combined" in sys.argv
state = joint.load("joint-results/joint.npz") if combined else joint.reference()
with np.load("combined-results/combined.npz" if combined else "angular.npz",allow_pickle=False) as z:
    theta = z["theta"]
    for k in state:
        np.testing.assert_array_equal(state[k],z[k])


jax_state = jax.tree.map(j.asarray, state)


def log(x,t):
    params = dict(jax_state,theta=t)
    return fn(params,x.reshape(1,52)*ang.b.L)[1][0]


grad = jax.jit(jax.grad(log,0))
hess = jax.jit(jax.hessian(log,0))
basis = jax.jit(jax.grad(log,1))
results = []
for x in np.random.default_rng(40927).random((3,26,2)):
    args = tuple(state.values())
    E,F,A,K = ang.observables(x,args)
    flat = j.asarray(x.ravel())
    t = j.asarray(theta)
    g = grad(flat,t)
    true_E = -float(j.trace(hess(flat,t))+g@g)/ang.DEN + ang.b.potential(x)/(ang.b.L*26)
    obs_error = float(np.max(abs(F-np.asarray(basis(flat,t)))))
    log_error = abs(float(log(flat,t))-ang.tr.logamp(x,*args)-F@theta)
    error = abs(true_E-(E+A@theta-theta@K@theta))
    results.append(dict(energy_error=error,basis_error=obs_error,log_error=log_error))
    assert error<1e-8 and obs_error<1e-8 and log_error<1e-8
print(json.dumps(results,indent=2))
