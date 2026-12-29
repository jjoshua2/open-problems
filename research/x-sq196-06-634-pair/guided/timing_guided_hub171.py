"""Diagnostic timing of guided burn and ordinary production sweeps on frozen #634 inputs.
No energy is measured. Prints after every phase so partial timings survive."""
import json, sys, time, resource
from pathlib import Path
import jax
jax.config.update("jax_enable_x64", True)
import netket as nk
import numpy as np
from qrec_verify import external as X, guided as G, hamiltonians as H, research as R, score as S

which = sys.argv[1]  # first | second
host = sys.argv[2]   # c | jax
seed = 9411829
inst = json.loads(Path("instance.json").read_text())
system = H.build(inst)
def log(*a):
    print(time.strftime("%H:%M:%S"), *a, "rss_mb", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024, flush=True)
if which == "first":
    sm = S.spin_sampler(system, 256, 16)
else:
    sm = S.second_sampler(system, inst, spin_chains=1024)
if host == "c":
    state = X.load_state("c:square.so", "square.dat", inst, chunk=8192)
else:
    state = X.load_state("jax:state.py:build", "state.npz", inst, chunk=64)
try:
    nrep = 256 * 16 if which == "first" else 1024
    t = time.perf_counter()
    v = nk.vqs.MCState(sm, model=state.model, variables=state.variables, sampler_seed=seed,
                       n_samples=4096, n_discard_per_chain=0, chunk_size=4096)
    log(which, host, "MCState built", "replicas", nrep, "s", round(time.perf_counter() - t, 1))
    t = time.perf_counter()
    q = G.GuidedBurn(v, "state.npz", seed)
    log("GuidedBurn init s", round(time.perf_counter() - t, 1))
    res = {"which": which, "host": host, "replicas": nrep, "revision": R.source_digest()}
    g = []
    for i in range(3):
        t = time.perf_counter()
        q.advance(1)
        jax.block_until_ready(v.sampler_state)
        dt = time.perf_counter() - t
        g.append(dt)
        log("guided sweep", i, "s", round(dt, 2))
    res["guided_seconds_per_sweep"] = g
    x = np.array(getattr(v.sampler_state, "sigma", getattr(v.sampler_state, "σ", None)), dtype=np.int8)
    t = time.perf_counter(); ref = state.host(x); tk = time.perf_counter() - t
    log("host batch rows", len(x), "s", round(tk, 2), "rows/s", round(len(x) / tk, 1))
    res["host_rows"] = int(len(x)); res["host_rows_per_s"] = len(x) / tk
    o = []
    for i in range(3):
        t = time.perf_counter()
        draws = v.sample(chain_length=1, n_discard_per_chain=0)
        jax.block_until_ready(draws)
        dt = time.perf_counter() - t
        o.append(dt)
        log("ordinary sweep", i, "s", round(dt, 2))
    res["ordinary_seconds_per_sweep"] = o
    res["guided_report"] = q.report
    res["maxrss_mb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024
    json.dump(res, open(f"timing_{which}_{host}.json", "w"), indent=1, default=str)
    log("done")
finally:
    state.close()
