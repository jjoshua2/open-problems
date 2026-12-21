#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Independent NumPy evaluation of state.py (same code path, xp=numpy) vs the JAX state."""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import state as S
import state_ode_smagp as ODE
inst = json.load(open(os.path.join(HERE, "instance.json")))
p = {k: np.asarray(v, float) for k, v in np.load(os.path.join(HERE, "states/square_26_P_13_13_30/params.npz")).items()}
d = np.load(os.path.join(HERE, "states/square_26_P_13_13_30/configs.npz"))
xs = d["x"] if "x" in d.files else d["xs"]
xs = np.asarray(xs, float).reshape(-1, xs.shape[-1])[:24]
fj = jax.jit(jax.vmap(lambda x: S.make_single(inst, xp=jnp)(p, x)))
sj, lj = fj(jnp.asarray(xs))
fn = ODE.make_single(inst, xp=np, mode="combined", n_steps=4, scheme="euler", use_amp=False)
out = [fn(p, x) for x in xs]
sn = np.array([float(np.real(o[0])) for o in out]); ln = np.array([float(np.real(o[1])) for o in out])
res = dict(n=len(xs), max_abs_dlog_abs=float(np.max(np.abs(np.asarray(lj) - ln))),
           sign_match=int(np.sum(np.sign(np.asarray(sj)) == np.sign(sn))),
           ode_s_par_norm=float(np.linalg.norm(p["ode_s_par"])), ode_s_anti_norm=float(np.linalg.norm(p["ode_s_anti"])))
res["pass"] = res["max_abs_dlog_abs"] < 1e-9 and res["sign_match"] == res["n"]
print(json.dumps(res))
json.dump(res, open(os.path.join(HERE, "parity_numpy.json"), "w"), indent=1)
