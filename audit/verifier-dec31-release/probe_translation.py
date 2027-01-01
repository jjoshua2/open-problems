"""Repeat a specific two-sector check with the bundled verifier's JAX state loader.

Pass a PR number, the instance ID and a local instance.json, state.py and params.npz.
Obtain the exact files from translations.csv. Retain any neighbouring Python modules
from the specified commit. Use a clean environment with child isolation.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import jax
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "verifier"))
from qrec_verify import continuum as C, external as EX, isolate

jax.config.update("jax_enable_x64", True)


def probe(cell, seed, logpsi):
    x = np.random.default_rng(seed).uniform(size=(2, cell.n, cell.dim)) @ cell.A
    points, phase = [x], []
    for electron in (0, cell.n_up):
        for vector in cell.A:
            y = x.copy()
            y[:, electron] += vector
            points.append(y)
            phase.append(float(cell.ks @ vector))
    batch = np.stack(points).reshape(-1, cell.n * cell.dim)
    z = np.asarray(jax.jit(logpsi)(batch)).reshape(len(points), 2)
    delta = z[1:] - z[0] - 1j * np.asarray(phase)[:, None]
    return np.maximum(np.abs(delta.real), np.abs(C._wrap_angle(delta.imag))).reshape(2, -1).max(axis=1)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("pr")
    ap.add_argument("instance")
    for k in ("instance_json", "state", "params"):
        ap.add_argument(k, type=Path)
    a = ap.parse_args()
    with (HERE / "translations.csv").open(newline="") as f:
        row, = [r for r in csv.DictReader(f) if (r["pr"], r["instance"]) == (a.pr, a.instance)]
    for path, key in ((a.instance_json, "instance"), (a.state, "source"), (a.params, "parameters")):
        if hashlib.sha256(path.read_bytes()).hexdigest() != row[key + "_sha256"]:
            raise SystemExit("File digest mismatch for " + key)
    inst = json.loads(a.instance_json.read_text())
    if inst["instance_id"] != a.instance or not isolate.enabled() or not isolate.sandbox_wanted():
        raise SystemExit("Use the specified instance and an isolated export")
    st = EX.load_state(f"jax:{a.state}:build", str(a.params), inst)
    try:
        e = probe(C.cell_from_instance(inst), int(row["seed"]), C.logpsi_fn(st.model, st.variables))
        print("Worst up and down residuals", *e)
        return int(not np.all(np.isfinite(e) & (e <= 1e-6)))
    finally:
        st.close()


if __name__ == "__main__":
    sys.exit(main())
