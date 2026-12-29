"""Diagnostic amplitude throughput on the frozen #634 JAX state. Not an energy."""
import json, time, resource
import numpy as np
import jax
import state
jax.config.update("jax_enable_x64", True)
params = dict(np.load("state.npz"))
op = jax.jit(state.build(json.load(open("instance.json"))))
ref = np.load("ref-57013.npz")
print("ref keys", ref.files, flush=True)
X = ref["x"].reshape(-1, 196)
rng = np.random.default_rng(171)
out = {}
for n in (64, 512):
    idx = rng.integers(0, len(X), size=n)
    xs = X[idx].copy()
    t0 = time.perf_counter(); y = op(params, xs).block_until_ready(); tc = time.perf_counter() - t0
    t0 = time.perf_counter()
    for _ in range(2):
        y = op(params, xs).block_until_ready()
    rate = 2 * n / (time.perf_counter() - t0)
    out[n] = dict(rate=rate, compile_s=tc, finite=bool(np.isfinite(y).all()))
    print(n, "compile_s %.1f" % tc, "rate %.1f/s" % rate, "finite", bool(np.isfinite(y).all()), flush=True)
out["maxrss_kb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
print("maxrss_kb", out["maxrss_kb"])
json.dump(out, open("throughput_hub171.json", "w"), indent=1)
