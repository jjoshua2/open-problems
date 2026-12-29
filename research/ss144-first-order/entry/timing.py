"""Diagnostic timing of verifier sweeps. No energy estimate."""
import json, sys, time, resource
from pathlib import Path
import jax
jax.config.update("jax_enable_x64", True)
import netket as nk
from qrec_verify import external as X, hamiltonians as H, score as S
which, lib = sys.argv[1], sys.argv[2]
inst = json.loads(Path("instance.json").read_text()); system = H.build(inst)
sm = S.spin_sampler(system, 256, 16) if which == "first" else S.second_sampler(system, inst, spin_chains=1024)
state = X.load_state("c:" + lib, "state.bin", inst, chunk=8192)
try:
    v = nk.vqs.MCState(sm, model=state.model, variables=state.variables, sampler_seed=9411829, n_samples=4096, n_discard_per_chain=0, chunk_size=4096)
    o = []
    for i in range(3):
        t = time.perf_counter(); d = v.sample(chain_length=1, n_discard_per_chain=0); jax.block_until_ready(d)
        o.append(time.perf_counter() - t); print(which, lib, i, round(o[-1], 2), flush=True)
    json.dump(dict(which=which, lib=lib, seconds_per_sweep=o), open(f"../checks/timing_{which}_{lib}.json", "w"), indent=1)
finally:
    state.close()
