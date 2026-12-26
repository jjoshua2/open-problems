"""Löwdin integrals with slab-wise expansion of PySCF's fourfold layout."""

import json
import sys
from pathlib import Path

import numpy as np
import pyscf
from pyscf import ao2mo
from qrec_verify import chem


def slabs(eri, n):
    # For a pair (i,j), take the packed lower triangle as in ao2mo.restore.
    lo, hi = (
        np.minimum.outer(np.arange(n), np.arange(n)),
        np.maximum.outer(np.arange(n), np.arange(n)),
    )
    pair = hi * (hi + 1) // 2 + lo
    for idx in pair:
        a = eri[idx[:, None, None], pair]
        b = eri[pair, idx[:, None, None]]
        # Keep the order of all eight summands in chem.integrals.
        yield (a + a + a + a + b + b + b + b) / 8


def main():
    inst = json.loads(Path("instance.json").read_text())
    mol = chem.molecule(inst)
    n = mol.nao
    assert (
        n == inst["n_sites"]
        and n in (70, 102)
        and chem.params(inst) == dict(n_up=n // 2, n_dn=n // 2, R=1.4, basis="STO-6G")
    )
    X = chem.loewdin(mol.intor("int1e_ovlp"))
    h = X.T @ (mol.intor("int1e_kin") + mol.intor("int1e_nuc")) @ X
    h = (h + h.T) * 0.5
    print(pyscf.__version__, n, mol.energy_nuc(), np.linalg.norm(h), flush=True)
    eri = ao2mo.kernel(mol, X, compact=True, max_memory=320)
    path = Path("run")
    path.mkdir(exist_ok=True)
    if sys.argv[1:] == ["check"]:
        for name, v in [("e_nuc", mol.energy_nuc()), ("h", h)]:
            if not np.array_equal(np.load(path / (name + ".npy")), v):
                raise ValueError(name)
        ref = np.load(path / "eri.npy", mmap_mode="r")
        delta = max(
            np.abs(x - y).max() for x, y in zip(slabs(eri, n), ref, strict=True)
        )
        print("max_abs_error", delta)
        if not delta < 1e-13:
            raise ValueError(delta)
    else:
        if (path / "tight.mpo").exists():
            raise ValueError("Use fresh run")
        np.save(path / "h", h)
        np.save(path / "e_nuc", mol.energy_nuc())
        out = np.lib.format.open_memmap(
            path / "eri.npy", mode="w+", dtype="float64", shape=(n,) * 4
        )
        for i, x in enumerate(slabs(eri, n)):
            out[i] = x
        out.flush()
        print("complete", out.size)


if __name__ == "__main__":
    main()
