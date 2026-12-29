"""CPU preflight before full scoring. Use the upstream environment."""
import json,time
import numpy as np
import jax
import state
jax.config.update("jax_enable_x64",True)
params=dict(np.load("state.npz"))
op=jax.jit(state.build(json.load(open("instance.json"))))
D="../../acceptance/out/"
x=np.load(D+"panel-22-0.npz")['xs'][26,0]
for n in (64,512,4096):
    xs=np.load(D+"hold-57013.npz")['xs'].reshape(-1,196)[:n].copy()
    xs[0]=x
    val=op(params,xs).block_until_ready()
    start=time.perf_counter()
    for _ in range(2):
        y=op(params,xs).block_until_ready()
    print(n,2*n/(time.perf_counter()-start), y[0],np.isfinite(y).all(),flush=True)
