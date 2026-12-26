"""Compare every element to previously cached Löwdin integrals in run/."""

import json
from pathlib import Path

import numpy as np
import pyscf
from qrec_verify import chem

print("Rebuilding under PySCF", pyscf.__version__, flush=True)
ref = chem.integrals(json.loads(Path("instance.json").read_text()))
for key in ["e_nuc", "h", "eri"]:
    old = np.load(Path("run") / (key + ".npy"), mmap_mode="r")
    new = np.asarray(ref[key])
    assert old.shape == new.shape and old.dtype == new.dtype == np.float64
    error = max(
        np.abs(a - b).max() for a, b in zip(np.atleast_1d(old), np.atleast_1d(new))
    )
    print(key, old.size, "max_abs_error", float(error), flush=True)
    if not error <= 1e-13:
        raise ValueError(key)
