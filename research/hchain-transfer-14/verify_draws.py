"""Validate direct samples against right-to-left amplitudes of a restored state."""

import json
import shutil
import tempfile
from pathlib import Path

from archive import names
from born import draw
from checkpoint import DMRGDriver, MPSTools, SymmetryTypes
from spin_check import check

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    n = json.loads(Path("instance.json").read_text())["n_sites"]
    if n not in (70, 102):
        raise ValueError(n)
    with tempfile.TemporaryDirectory() as work:
        for name in names("P200", n):
            name = name.replace("P200", "FINAL")
            shutil.copyfile(Path("run/restore") / name, Path(work) / name)
        driver = DMRGDriver(
            scratch=work, symm_type=SymmetryTypes.SU2, n_threads=1, stack_mem=96 << 20
        )
        driver.initialize_system(n_sites=n, n_elec=n, spin=0)
        ket = driver.load_mps(tag="FINAL", nroots=1)
        state = MPSTools.from_block2(driver.mps_change_to_sz(ket, "DRAWS"))
        if len(state.tensors) != n:
            raise ValueError(n)
        detail = check(state)
        x, logp, stats = draw(state, 1024, seed=1947)
        print(
            json.dumps(
                dict(n=n, seed=1947, draws=len(x), state=detail, draw_stats=stats),
                indent=2,
            )
        )
