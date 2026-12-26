"""Compare the eight archived PR 86 occupied-orbital sets with the verifier's HF reference."""
from pathlib import Path
import argparse
import csv
import json
import sys

import numpy as np

import recheck

BASE = "https://raw.githubusercontent.com/"
BUNDLE = BASE + recheck.ARTIFACTS + "heg-planewave/"
DATA = BASE + ("quantum-many-body-leaderboard/quantum-many-body-leaderboard/"
               "8f93cdc52874c5da118c520485f6ce9b5d2eda16/data/")


def one(row, cache):
    from qrec_verify import continuum as ct
    name = row["instance"]
    leaf = name.split("/")[1]
    if row["pr"] != "86" or name != "HEG2D/" + leaf:
        raise ValueError("Expected an archived PR 86 entry")
    folder = cache / "86" / row["checkpoint_sha256"]
    recheck.materialize(folder, "state.py", BUNDLE + "heg_planewave_slater_parametric.py", row["source_sha256"])
    params = recheck.materialize(folder, "params.npz", BUNDLE + f"params/HEG2D_{leaf}.npz",
                                 row["checkpoint_sha256"])
    instance = recheck.materialize(folder, "instance.json", DATA + name + ".json", row["instance_sha256"])
    inst = json.loads(instance.read_text())
    if inst["instance_id"] != name:
        raise ValueError("Wrong instance")
    cell = ct.cell_from_instance(inst)
    u, d, open_shell = ct.occupied_k(cell)
    if open_shell:
        raise ValueError("Need an unambiguous closed shell")
    with np.load(params, allow_pickle=False) as z:
        for key, expected in (("k_up", u), ("k_down", d)):
            # Allow column permutations of a determinant but no missing
            # orbitals, duplicates or changes of momenta.
            actual = z[key]
            if actual.shape != expected.shape or sorted(map(tuple, actual)) != sorted(map(tuple, expected)):
                raise ValueError(f"{name}: different orbitals in {key}")
    return float(ct.hf_energy(cell)["E_HF_per_electron"])


def main():
    sys.path.insert(0, str(recheck.ROOT / "verifier"))
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "qmbl-rechecks")
    a = p.parse_args()
    with (recheck.TABLE.parent / "followup/qmbl_528.csv").open(newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["pr"] == "86"]
    if len({r["instance"] for r in rows}) != 8 or len(rows) != 8:
        p.error("Expected eight distinct PR 86 checkpoints")
    for row in rows:
        value = one(row, a.cache)
        np.testing.assert_allclose(value, float(row["reference_value"]), atol=1e-12, rtol=1e-12)
        print(row["instance"], value, "Ha/e")


if __name__ == "__main__":
    main()
