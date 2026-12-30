"""Fix one signed control on the earlier 1006404 parent observations."""

import json
from pathlib import Path
import numpy as np
from frozen import terms, digest
from order import saved, prev


def pilot():
    (p, q), s, *_ = saved("bcc")
    assert s.shape == (256, 48)
    path = prev / "sampler.npz"
    assert int(np.load(path)["seed"]) == 1006404
    scale = float(np.sqrt(np.mean(np.exp(2 * (q[:, :, 1] - p[:, :, 1])))))
    raw, inf, z = terms(p, q, s, -1, scale)
    target = json.loads((prev / "bcc.json").read_text())["all"]["joint"]["raw"]
    np.testing.assert_allclose(raw, target, atol=1e-9, rtol=0)
    u = z["hermitian"]
    beta = np.mean((u - u.mean()) * inf) / np.var(u)
    return dict(
        seed=1006404,
        inputs={f.name: digest(f) for f in [path, *sorted(prev.glob("joint-*.npz"))]},
        raw=raw,
        scale=scale,
        orientation=-1,
        coefficients=dict(hermitian=beta),
    )


if __name__ == "__main__":
    out = pilot()
    print(out["scale"], out["coefficients"], out["raw"])
    Path("parent-plan.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n"
    )
