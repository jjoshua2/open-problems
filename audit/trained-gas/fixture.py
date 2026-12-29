"""Two short in-process regression runs on the trusted synthetic PR 14 test form.
Usage: PYTHONPATH="$repo:$repo/tests" python fixture.py 4 > fixture-results.json
"""
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
import time

from test_heg_kernels import C, HK, state


def run(workers):
    with TemporaryDirectory() as tmp:
        inst, st = state("capped3d-both-spins", Path(tmp))
        for second, method in [(False, "revrev"), (True, "fdpsi")]:
            kernel = HK.select(inst, st.variables)
            t = time.perf_counter()
            result = C.evaluate(inst, st.model, st.variables, seed=3171+int(second),
                                min_samples=4096, max_hours=1, n_burn=100, burn_paths=0,
                                chunk=16, second=second, method=method, heg_workers=workers,
                                kernel=kernel, log=lambda *msg: print(*msg, file=sys.stderr, flush=True))
            keys = ("variant", "state_hash", "status", "n_samples", "seed", "n_burn", "evidence",
                    "heg_workers", "heg_kernel", "failed_stage", "stop", "energy_per_site", "sigma_per_site")
            item = {name: result.get(name) for name in keys}
            checks = ("heg_kernel", "kinetic_paths")
            gates = result.get("physics_gates", [])
            item.update(physics=[g for g in gates if g["name"] in checks],
                        elapsed_s=time.perf_counter()-t, gates=result.get("gates", []),
                        other_physics=[g for g in gates if g["name"] not in checks])
            yield item


if __name__ == "__main__":
    print(json.dumps(list(run(int(sys.argv[1]))), indent=2, allow_nan=False, default=lambda x: x.item()))
