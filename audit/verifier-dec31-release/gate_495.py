"""Non-production diagnostic of the packaged #495 derivatives on 4 synthetic rows."""
import json
import os
from pathlib import Path
import time

import jax
import numpy as np
from qrec_verify import continuum as c, heg_kernels as hk, external, research as r, isolate

assert isolate.enabled() and os.getenv("QMBL_CHILD_SANDBOX", "1") == "1"
assert jax.config.jax_enable_x64 and jax.default_backend() == "cpu"
assert r.source_digest() == "3ed2ca8b3f551ffc489cb9070847cacaa5750ce34fb511013160ed021c9bbd15"
for name, (_, digest) in json.loads(Path("mixed-records.json").read_text())["495"]["source"].items():
    assert r.file_digest(Path("original") / name) == digest
inst = json.loads(Path("original/instance.json").read_text())
s = external.load_state("jax:original/state.py:build", "original/params.npz", inst,
                        read_only=[str(Path("original").resolve())])
k, reason = hk.automatic(inst, s.variables)
assert k and k.name == "capped3d", reason
cell = k.cell
x = (np.random.default_rng(495).random((4, cell.n, 3)) @ cell.A).reshape(4, -1)
lp = jax.jit(c.logpsi_fn(s.model, s.variables))
info = {}
for name in ("revrev", "fdpsi"):
    f = jax.jit(c.local_energy_parts_fn(s.model, s.variables, cell, cell.coulomb(), name))
    compiled = f.lower(x).compile()
    scratch = compiled.memory_analysis().temp_size_in_bytes
    assert scratch < 3 * 1024**3
    if name == "revrev":
        check = hk.Check(k, lp, compiled)
        assert check.amplitudes(x) and check.energies(x, 4), check.problem
        info["max_abs"] = check.worst
    else:
        jax.block_until_ready(compiled(x))
    t = time.perf_counter()
    v = jax.block_until_ready(compiled(x))
    info[name] = dict(seconds_per_row=(time.perf_counter()-t)/len(x), scratch=scratch)
    assert all(np.isfinite(a).all() for a in v)
print(json.dumps(info, indent=2, allow_nan=False))
