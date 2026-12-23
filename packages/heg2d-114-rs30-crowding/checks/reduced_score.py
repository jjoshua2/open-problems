"""Score the packaged state with the official verifier's own code at a reduced budget.

    python reduced_score.py VERIFIER PACKAGE INSTANCE.json SEED OUT.json

Every physics gate of the first measurement runs with its official threshold and the state is loaded in the
verifier's isolated child process. Three things differ from `op_verify.py score`, so this is not a qualifying score:
16 chains instead of 128, 64 samples instead of 65,536 (too few for the statistical gates, which
full_budget_mixing.py tests instead), and the kinetic energy by the verifier's finite differences (the method of the
official second measurement) with the first measurement's method as the cross-check.
The continuity and gradient gates evaluate log psi on 4,096 configurations at once, which needs a 23 GB block for this
state. To fit 15 GB of memory they get the same function evaluated in batches of 128.
"""
import json
import os
import sys

import numpy as np

os.environ["JAX_ENABLE_X64"] = "1"          # as op_verify.py runs; must be set before jax loads
verifier, package, instance, seed, out = sys.argv[1:]
sys.path.insert(0, verifier)
from qrec_verify import continuum, external, score

official = continuum.continuity_gates


def in_batches(lp, *args, **kwargs):
    return official(lambda x: np.concatenate([np.asarray(lp(x[i:i + 128])) for i in range(0, len(x), 128)]), *args, **kwargs)


continuum.continuity_gates = in_batches
inst = json.load(open(instance))
st = external.load_state(f"jax:{package}/state.py:build", f"{package}/checkpoint.npz", inst)
card = continuum.evaluate(inst, st.model, st.variables, seed=int(seed), min_samples=64, method="fdpsi",
                          n_chains=16, block=4, chunk=2, log=lambda s: print(s, flush=True))
card["isolation"] = st.info
st.close()
open(out, "w").write(score.to_json(card))
print(card["status"], card["energy_per_site"], card["sigma_per_site"])
for g in card["physics_gates"]:
    print(g["name"], g["pass"], g["value"])
