"""Compare the isolated mathematical correction on fixed data in FP64. No sampler."""
import json,time
from pathlib import Path
import jax
jax.config.update("jax_enable_x64",True)
import jax.numpy as jnp
import numpy as np
import candidate,compact_candidate,harmonics

x = np.load("39/390253.npz")["x"][:,100:116].reshape(-1,42)
v = []
result = {}
for m in [candidate, compact_candidate, harmonics]:
    def f(z):
        return m.correction(z[None,:])[0]
    def one(z):
        return f(z),jax.grad(f)(z),jnp.trace(jax.hessian(f)(z))
    v.append(jax.device_get(jax.jit(jax.vmap(one))(jnp.asarray(x[:32]))))
    fun = jax.jit(m.correction)
    inputs = jnp.asarray(x)
    y = np.asarray(fun(inputs))
    times = []
    for rep in range(7):
        t = time.process_time()
        for _ in range(20):
            fun(inputs).block_until_ready()
        times.append((time.process_time()-t)*50)
    result[m.__name__] = dict(cpu_ms_per_1024=float(np.median(times)))
    if m is candidate:
        ref = y
    else:
        result["max_value_error_1024"] = float(np.max(np.abs(y-ref)))
result["max_errors_32"] = {name:float(np.max(abs(a-b))) for name,a,b in zip(("value","gradient","laplacian"),v[0],v[-1])}
assert result["max_value_error_1024"] < 1e-12 and max(result["max_errors_32"].values())<1e-12
print(result)
Path("compact-check.json").write_text(json.dumps(result,indent=2)+"\n")
