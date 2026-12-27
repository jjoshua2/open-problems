"""Time the entire original and corrected log-amplitude call on fixed 2D positions."""
from pathlib import Path
import json,time
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import numpy as np
import candidate,harmonics

inst=json.loads(Path("39/instance.json").read_text())
p = dict(np.load("39/params.npz"))
x = jnp.asarray(np.load("39/390253.npz")["x"][:,100:116].reshape(-1,42))
stats = {}
for label,build in [('parent',candidate.base_build), ('direct',candidate.build), ('harmonics',harmonics.build)]:
    f = jax.jit(build(inst))
    v = []
    for i in range(0,len(x),64):
        v.append(jax.device_get(f(p,x[i:i+64])))
    sign, log = map(np.concatenate,zip(*v))
    if label == 'direct':
        signs, ref = sign, log
    if label == 'harmonics':
        assert np.array_equal(signs,sign)
        stats["max_log_error"] = float(np.max(abs(log-ref)))
        assert stats["max_log_error"] < 1e-10
    arr = x[:64]
    ts = []
    for j in range(8):
        t = time.process_time()
        for _ in range(8):
            jax.block_until_ready(f(p,arr))
        ts.append((time.process_time()-t)*1000/8)
    stats[label] = float(np.median(ts[1:]))
    print(label,stats[label],flush=True)
Path("full-cost.json").write_text(json.dumps(dict(units="CPU ms per 64 configurations",**stats),indent=2)+"\n")
