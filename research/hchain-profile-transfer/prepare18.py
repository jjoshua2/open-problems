"""Generate the H70 R=1.8 cache with the same slab expansion used at R=1.4."""

import json
from pathlib import Path

import numpy as np
import pyscf
from integrals import slabs
from pyscf import ao2mo
from qrec_verify import chem


def build():
    inst = json.loads(Path("instance.json").read_text())
    mol = chem.molecule(inst)
    if (
        mol.nao != 70
        or inst["instance_id"] != "Hchain/chain_70_O_R1.8_sto6g"
        or chem.params(inst) != {"n_up": 35, "n_dn": 35, "R": 1.8, "basis": "STO-6G"}
    ):
        raise ValueError("wrong instance")
    x = chem.loewdin(mol.intor("int1e_ovlp"))
    h = x.T @ (mol.intor("int1e_kin") + mol.intor("int1e_nuc")) @ x
    h = (h + h.T) * 0.5
    print(pyscf.__version__, mol.energy_nuc(), np.linalg.norm(h), flush=True)
    run = Path("run")
    run.mkdir(exist_ok=True)
    if any(run.glob("*.mpo")) or any(run.glob("*.npy")):
        raise ValueError("use an empty cache")
    eri = ao2mo.kernel(mol, x, compact=True, max_memory=320)
    np.save(run / "e_nuc", mol.energy_nuc())
    np.save(run / "h", h)
    out = np.lib.format.open_memmap(
        run / "eri.npy", mode="w+", dtype="float64", shape=(70,) * 4
    )
    for i, block in enumerate(slabs(eri, 70)):
        out[i] = block
    out.flush()
    print("stored", out.size, flush=True)


if __name__ == "__main__":
    build()
