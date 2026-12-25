"""Independent upper bounds: Hartree-Fock for every molecule from the official file. Diagnostic only.

Usage: hf_compare.py OFFICIAL_CLONE PACKAGE_DIR
A Hartree-Fock energy in a Gaussian basis is a variational upper bound on the continuum energy, so it must lie
above the floor. It also tests units and conventions: with the geometry read as bohr and the nuclear repulsion
included, it must land close to the energies listed on the instance.
"""
import json, sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path
from pyscf import gto, lib, scf

official, package = map(Path, sys.argv[1:3])


def one(r):
    lib.num_threads(1)
    d = json.load(open(official / "data" / (r["id"] + ".json")))
    p = d["params"]
    mol = gto.M(atom=[(g["el"], g["r"]) for g in p["geometry"]], unit="Bohr", basis="cc-pvdz",
                charge=p["charge"], spin=p["N_up"] - p["N_dn"], verbose=0)
    mf = scf.UHF(mol)
    mf.max_cycle = 200
    e = mf.kernel()
    listed = min(x["energy"] for x in d["rows"] if x["energy"] is not None)
    lo = Q(r["nuclear_lower_exact"])
    return r["id"], e, listed, float(Q(r["lower_total"])), float(mol.energy_nuc()) - float(lo), mf.converged


if __name__ == "__main__":
    rows = json.load(open(package / "united_registered.json"))
    with ProcessPoolExecutor(3) as ex:
        out = list(ex.map(one, rows))
    print("molecules", len(out), " converged", sum(x[5] for x in out))
    print("floor above Hartree-Fock:", [x[0] for x in out if x[3] >= x[1]])
    rel = sorted(((x[1] - x[2]) / abs(x[2]), x[0], x[1], x[2]) for x in out)
    print("(HF - listed)/|listed|: lowest %.4f %s; highest %.4f %s" % (*rel[0][:2], *rel[-1][:2]))
    print("nuclear repulsion, PySCF minus certified floor: min %.1e max %.1e" % (min(x[4] for x in out), max(x[4] for x in out)))
    print("(HF - floor)/|HF|: min %.3f max %.3f" % (min((x[1] - x[3]) / -x[1] for x in out), max((x[1] - x[3]) / -x[1] for x in out)))
    for x in rel[:3] + rel[-3:]:
        print("  ", *x)
