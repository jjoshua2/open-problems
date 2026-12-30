"""Fixed FCC 136 double-build regression. Exit 1 on a numerical mismatch."""

import hashlib
import json
from pathlib import Path

import numpy as np
import engine
from states30 import load, root, here


def observations(E, p, x):
    l, s, *_ = E.run(p, x)
    v, u, g, _ = E.run(p, x[:3], 1)
    e, z, w, lap, g2 = E.energy(p, x[:3])
    return dict(
        log=l,
        sign=s,
        drift_log=v,
        drift_sign=u,
        gradient=g,
        energy_log=z,
        energy_sign=w,
        energy=e * 1e6 / 136,
        kinetic=-(lap + g2) * 1e6 / (2 * 30**2 * 136),
        grad_kinetic=g2 * 1e6 / (2 * 30**2 * 136),
    )


def compare(got, ref):
    if got.keys() != ref.keys():
        raise ValueError("probe columns differ")
    result = {}
    for k, r in ref.items():
        x = got[k]
        if x.shape != r.shape or not np.isfinite(x).all() or not np.isfinite(r).all():
            raise ValueError(f"invalid {k}")
        limit = (
            0 if k.endswith("sign") else 1e-6 if k.endswith("log") or k == "gradient" else 1e-4
        )
        err = float(abs(x - r).max())
        result[k] = dict(max_abs=err, limit=limit, passed=err <= limit)
    span = float(np.ptp(got["log"] - ref["log"]))
    result["relative_log"] = dict(max_abs=span, limit=1e-6, passed=span <= 1e-6)
    return dict(passed=all(q["passed"] for q in result.values()), columns=result)


def main():
    def sha(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()

    data = here / "fcc/known136.npz"
    if sha(data) != "32b056dee1cb7163662b7adb5440895085824dbc5d787f86387c9ece2ff5e459":
        raise ValueError("wrong reference archive")
    with np.load(data, allow_pickle=False) as saved:
        ref = dict(saved)
    x = ref.pop("x")
    I, m = load(30)
    p = m["parent"]
    E = engine.Engine(I, p, "double")
    result = compare(observations(E, p, x), ref)
    result.update(
        binary=sha(Path(E.lib._name)),
        engine=sha(root / "train/engine.cpp"),
        state=sha(root / "state.py"),
        instance="HEG3D/fcc_136_P_85_51_30",
        log_probes=8,
        energy_probes=3,
    )
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
