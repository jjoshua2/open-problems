"""Compare an archived fast HEG evaluator with the pinned wavefunction in FP64."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import recheck

OLD = "afc3ad7bd96d6f02bff0026a8fbc1871af5c15b8"
FIXED = "ea71ce1ace96bb6ca8702ebbed02cd8bf25f66d9"
SOURCE = "https://raw.githubusercontent.com/jjoshua2/open-problems/{}/research/fast-heg/kernels/{}"


def load_kernel(top, cache, row):
    # parflow and parcrowd import state.py. Only use archived, reviewed code at the recorded hash.
    sys.path.insert(0, str(top / "kernels"))
    import par
    info = {"file": os.path.relpath(cache / "state.py", top)}
    par.SRC = [info["file"]]
    inst = json.loads((cache / "instance.json").read_text())
    if inst["model"] != "HEG2D" or inst["lattice"] != "square":
        raise ValueError("Fixture requires a square 2D cell")
    with np.load(cache / "params.npz", allow_pickle=False) as z:
        p = {name: np.asarray(value, float) for name, value in z.items()}
    if row["category"] == "capped-flow":
        from parflow import flow
        block, lib = flow(info, inst, p)
    elif row["category"] == "crowding-backflow":
        from parcrowd import crowd
        block, lib = crowd(info, inst, p)
    else:
        block = par.Par()
        lib = par.sjb(block, inst, p)
    n = int(inst["n_sites"])
    k = par.Kern(lib, block, 2 * n)
    return k, inst, recheck.digest(Path(lib._name))


def candidate(top, cache, row, amplitudes_only):
    k, inst, library_sha = load_kernel(top, cache, row)
    n = int(inst["n_sites"])
    length = np.sqrt(np.pi * n) * float(inst["params"]["rs"])
    x = np.random.default_rng(913).random((8, 2 * n)) * length
    sign, logabs = k.logpsi(x)
    if not (np.all(abs(sign) == 1) and np.isfinite(logabs).all()):
        raise ValueError("Invalid sign or log amplitude")
    report = {"x": x, "logpsi": logabs + 1j * np.angle(sign + 0j)}
    if not amplitudes_only:
        lp, lap, grad2 = k.lap(x)
        np.testing.assert_allclose(lp, logabs, atol=1e-8, rtol=0)
        report["kinetic"] = -0.5 * (lap + grad2)
    return report, library_sha


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pr", type=int)
    p.add_argument("--q04", action="store_true", help="Use the earlier Q-04 weights if replaced")
    p.add_argument("--dir", required=True, type=Path, help="new directory for the build and diagnostic")
    p.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "qmbl-rechecks")
    p.add_argument("--old", action="store_true", help="reproduce the historical failure")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--amplitudes-only", action="store_true", help="check log amplitude and phase, omit kinetic")
    mode.add_argument("--low-memory", action="store_true",
                      help="also evaluate directional derivatives on a directly imported, hash-pinned fixture")
    a = p.parse_args()
    if not __debug__ or os.environ.get("KDEF") or os.environ.get("KTAG"):
        p.error("Require assertions and a default compiler configuration")
    try:
        row = recheck.checkpoint(a.pr, q04=a.q04)
    except ValueError as e:
        p.error(str(e))
    if not row or row["category"] not in {"capped-sjb", "capped-flow", "crowding-backflow"}:
        p.error("Use a flagged square HEG2D entry. Include --q04 for a replaced checkpoint.")
    if a.low_memory:
        import kinetic_trace
        if kinetic_trace.PINS.get(a.pr) != row["state_sha256"]:
            p.error("This checkpoint uses the standard kinetic check. Omit --low-memory.")
    os.environ["JAX_ENABLE_X64"] = "1"
    root = a.dir.resolve()
    root.mkdir(parents=True, exist_ok=False)
    cache = (a.cache / str(a.pr) / row["weights_sha256"]).resolve()
    args = recheck.inputs(row, cache)
    rev = OLD if a.old else FIXED
    pins = json.loads((recheck.TABLE.parent / "sources.json").read_text())[rev]
    # Rebuild from scratch. Never reuse an old .so after changing a header or compiler flags.
    (root / "kernels").mkdir()
    for name, sha in pins.items():
        src = recheck.materialize(a.cache / "sources" / rev, name, SOURCE.format(rev, name), sha)
        shutil.copyfile(src, root / "kernels" / name)
    arrays, library_sha = candidate(root, cache, row, a.amplitudes_only)
    configs = root / "candidate.npz"
    np.savez(configs, **arrays)
    if a.low_memory:
        configs = root / "amplitudes.npz"
        np.savez(configs, x=arrays["x"], logpsi=arrays["logpsi"])
    meta = dict(pr=a.pr, kernel=rev, library_sha256=library_sha, files=pins, diagnostic_only=True,
                checkpoint=row["weights_sha256"], state=row["state_sha256"], instance=row["instance_sha256"],
                directional=a.low_memory,
                kinetic=not a.amplitudes_only, positions_sha256=hashlib.sha256(arrays["x"].tobytes()).hexdigest(),
                verifier=(recheck.ROOT / "verifier" / "REVISION").read_text().strip())
    (root / "provenance.json").write_text(json.dumps(meta, indent=2) + "\n")
    cmd = [sys.executable, str(recheck.ROOT / "verify.py"), "compare-evaluators", *args,
           "--configs", str(configs), "--chunk-size", "2", "--out", str(root / "comparison.json")]
    outcome = subprocess.call(cmd)
    if not a.low_memory or not (root / "comparison.json").is_file():
        return outcome
    # Keep the isolated amplitude report intact. Never replace a failed comparison.
    report = kinetic_trace.check(a.pr, cache, arrays, recheck.ROOT)
    (root / "directional.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps(report["checks"]["kinetic"]))
    return outcome or (0 if report["pass"] else 1)


if __name__ == "__main__":
    sys.exit(main())
