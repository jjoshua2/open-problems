"""Read archived numbers without importing the scorer."""
from pathlib import Path
import argparse
import json
import numpy as np


def compare_runs(before, after):
    with np.load(before, allow_pickle=False) as a, np.load(after, allow_pickle=False) as b:
        if set(a.files) != set(b.files) or len(a.files) != 30:
            raise ValueError("different or incomplete control outputs")
        for key in a.files:
            if a[key].shape != b[key].shape or a[key].dtype != b[key].dtype or a[key].tobytes() != b[key].tobytes():
                raise ValueError("control differs at " + key)
        return len(a.files)


def errors(d):
    ref = np.array(d["ref"])
    if ref.shape != (20,) or not np.isfinite(ref).all():
        raise ValueError("expected the full ordered 20-row fixture")
    candidates = {k: np.array(d[k]) for k in ("1", "4", "8")}
    candidates["fd4"] = (4*candidates["4"] - candidates["8"])/3
    for label, sl in (("recorded", slice(16)), ("compressed", slice(16, 20))):
        for name, kin in candidates.items():
            if kin.shape != ref.shape or not np.isfinite(kin).all():
                raise ValueError("invalid comparison data")
            diff = (kin-ref)[sl]
            print(label, name, "mean RMS max", *(f"{v:.8g}" for v in
                  (diff.real.mean(), np.mean(abs(diff)**2)**.5, abs(diff).max())))

    # In compare-evaluators the computed stencil is the reference for the supplied array.
    stencil = candidates["fd4"]
    limits = 1e-7 * (1 + abs(stencil))
    diff = abs(stencil - ref)
    failed = np.flatnonzero(diff > limits)
    print("failed indices", failed.tolist())
    if failed.size:
        i = int(np.argmax(diff - limits))
        print("largest excess at", i, "error", diff[i], "limit", limits[i])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--compare", nargs=2, type=Path)
    p.add_argument("--sweep", type=Path)
    args = p.parse_args()
    if args.compare:
        print("matching outputs", compare_runs(*args.compare))
    if args.sweep:
        with np.load(args.sweep, allow_pickle=False) as data:
            errors(data)
    else:
        errors(json.loads(Path(__file__).with_name("kinetic.json").read_text()))
