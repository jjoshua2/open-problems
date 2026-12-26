"""Build the cache from the fixed QMBL H102 geometry in instance.json."""

import json
from pathlib import Path

import numpy as np
from qrec_verify import chem

cache = Path("run")
cache.mkdir(exist_ok=True)
if (cache / "tight.mpo").exists():
    raise FileExistsError("Use a fresh run directory, an old operator exists")
inst = json.loads(Path("instance.json").read_text())
if (
    inst["instance_id"] != "Hchain/chain_102_O_R1_sto6g"
    or inst["n_sites"] != 102
    or inst["lattice"] != "chain"
    or chem.params(inst) != dict(basis="STO-6G", R=1.0, n_up=51, n_dn=51)
):
    raise ValueError("Wrong target")
I = chem.integrals(inst)
print(
    "integrals",
    I["n_orb"],
    I["e_nuc"],
    np.linalg.norm(I["h"]),
    np.linalg.norm(I["eri"]),
    flush=True,
)
for key in ["eri", "h", "e_nuc"]:
    np.save(cache / (key + ".npy"), I[key])
