"""Fit additive controls and fix thresholds using only the previous pilot."""

import hashlib
import json
from pathlib import Path
import numpy as np

base = Path(__file__).resolve().parents[1] / "gas-order"


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pilot(family):
    if family == "bcc":
        path = base / "bcc/pilot.npz"
        a = np.load(path)
        assert int(a["seed"]) == 1006411
        p, q = a["rows"].transpose(1, 0, 2, 3)
        return p, q, a["signs"], digest(path), 1
    path = base / "fcc/fresh.npz"
    a = np.load(path)
    assert int(a["seed"]) == 1363011 and list(a["names"]) == [
        "parent",
        "robust",
        "ordinary",
    ]
    p, q = a["rows"][:2]
    return (
        p[:, :, [0, 1, 3, 4]],
        q[:, :, [0, 1, 3, 4]],
        p[:, :, 2] * q[:, :, 2],
        digest(path),
        -1,
    )


def terms(p, q, sign, orientation, scale):
    if not np.isfinite([p, q]).all() or not (abs(sign) == 1).all():
        raise ValueError("invalid measurements")
    a, b = p[:, :, 0], q[:, :, 0]
    r = sign * np.exp(q[:, :, 1] - p[:, :, 1]) / scale
    w = r * r
    w = w / w.mean()
    raw = orientation * ((b * w).mean() - a.mean())
    inf = orientation * (w * (b - (b * w).mean()) - (a - a.mean()))
    z = r * (b - a)
    dk = r * r * (q[:, :, 2] - q[:, :, 3]) - (p[:, :, 2] - p[:, :, 3])
    return raw, inf, dict(hermitian=z, kinetic=dk)


def calibrate(family):
    p, q, s, sha, orientation = pilot(family)
    scale = float(np.sqrt(np.mean(np.exp(2 * (q[:, :, 1] - p[:, :, 1])))))
    raw, inf, c = terms(p, q, s, orientation, scale)
    out = dict(
        input=sha,
        scale=scale,
        orientation=orientation,
        raw=raw,
        energy_center=float(p[:, :, 0].mean()),
        energy_p95=float(np.quantile(abs(p[:, :, 0] - p[:, :, 0].mean()), 0.95)),
        influence_p95=float(np.quantile(abs(inf), 0.95)),
        coefficients={},
    )
    # Single-predictor fits. No intercept is added to the test estimate.
    for k, z in c.items():
        if family == "bcc" and k == "kinetic":
            continue
        out["coefficients"][k] = float(np.mean((z - z.mean()) * inf) / np.var(z))
    return out


if __name__ == "__main__":
    for k in ("bcc", "fcc"):
        out = calibrate(k)
        print(k, out)
        Path(k + "-plan.json").write_text(
            json.dumps(out, indent=2, allow_nan=False) + "\n"
        )
