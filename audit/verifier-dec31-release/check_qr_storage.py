"""Measure QR array storage on synthetic J1-J2 states. No production draws.

Run with the Python environment and full checkout of jjoshua2/verifier
552ed0c4a6715a32a28464b5ebf930a32c71d580. Pass its root as the only argument.
This checks the leading tensor arrays, not peak process memory.
"""
import sys
import tempfile
from pathlib import Path

import numpy as np

root = Path(sys.argv[1]).resolve()
sys.path[:0] = [str(root), str(root / "tests")]
from adapters.mps_numpy import write_mps
from qrec_verify import mps, mps_blocks as blocks, research
from test_mps import fake_inst, random_sector_mps, row_order

if research.source_digest() != "e0057278015d7edfddb0376c62060dba4a285a61d5912ce58322e427145e4e67":
    raise ValueError("wrong runtime")

inst = fake_inst("J1J2", 3, 4, "PO", J1=1., J2=0.5)
mixed = excess = uniform = 0
largest = 0.
for multiplicity in (1, 2, 3, 4, 8, 16):
    ts = random_sector_mps(12, "spin-half", [6], multiplicity, np.random.default_rng(12), float)
    with tempfile.TemporaryDirectory() as directory:
        path = write_mps(directory + "/shape.h5", ts, row_order(3, 4), "spin-half")
        operator = mps.mpo_for(inst, mps.load(path, inst)).W
    # Use each tensor's own dtype. The standard file writer promotes every
    # tensor together, which would erase the variation under test.
    for pos in [*range(12), "all", "none"]:
        tensors = [t * np.exp(.37j) if pos in (k, "all") else t for k, t in enumerate(ts)]
        plan = blocks.Plan(tensors.__getitem__, 12, operator, "spin-half")
        sampler = blocks.Sampler(plan)
        actual = sum(b.nbytes for site in sampler.B for b in site.values()) / 1e9
        original = plan.stored_gb()
        cfg = mps.spin_check_memory(plan, 512, 0.)
        scratch = 16 * (8 * cfg["sector_width"] + 4 * plan.n + 16) * 512 / 1e9
        held = cfg["gb"] - max(scratch, cfg["qr_scratch_gb"])
        if held + 1e-14 < original + actual:
            raise ValueError(("underestimate", multiplicity, pos, held, original, actual))
        if pos in ("all", "none"):
            uniform += 1
            if abs(held - 2 * original) > 1e-14:
                raise ValueError(("changed uniform budget", multiplicity, pos))
        else:
            mixed += 1
            excess += int(actual > original + 1e-14)
            largest = max(largest, actual / original)
print("Mixed cases", mixed, "old underestimates", excess, "largest canonical/original ratio", largest)
print("Unchanged uniform controls", uniform)
