"""Secondary BCC tail sensitivity and full chain deletion checks. No alternate result."""

import json
from pathlib import Path
import numpy as np
from qrec_verify import stats
from order import current
from frozen import terms
from controls import plan, se


def run():
    r, s, *_ = current("long")
    p, q = r
    cal = plan("bcc")
    _, inf, z = terms(p, q, s, 1, cal["scale"])
    rat = s * np.exp(q[:, :, 1] - p[:, :, 1]) / cal["scale"]
    w = rat**2
    shift = -cal["coefficients"]["hermitian"] * z["hermitian"]
    bank = np.stack([p[:, :, 0], w * q[:, :, 0], w, shift]).mean(1)

    def gain(d):
        u, v, h, x = d
        y = v / h - u
        return np.stack([y, y + x])

    raw = gain(bank.mean(1))
    outs = {}
    for j, name in enumerate(["raw", "hermitian"]):
        vals = []
        for i in range(bank.shape[1]):
            u = np.delete(bank, i, axis=1)
            delta = gain(u.mean(1))[j]
            v = gain((u.sum(1, keepdims=True) - u) / (u.shape[1] - 1))[j]
            vals.append([float(delta), se(v)])
        vals = np.array(vals)
        np.testing.assert_allclose(
            vals[:, 0],
            json.loads(Path("long.json").read_text())["controls"]["all"][name]["jack"],
            atol=1e-9,
            rtol=0,
        )
        a = inf if j == 0 else inf + shift - shift.mean()
        outs[name] = dict(
            all=raw[j],
            deletions=vals.tolist(),
            min_gain=float(vals[:, 0].min()),
            max_gain=float(vals[:, 0].max()),
            min_chain_z=float(np.min(vals[:, 0] / vals[:, 1])),
            hill={str(k): stats.hill_alpha(a.T, k) for k in (32, 64, 128, 256, 512)},
        )
    return dict(
        ratio_rhat=stats.rhat(rat.T)["rhat"], ratio_ess=stats.ess(rat.T), **outs
    )


if __name__ == "__main__":
    out = run()
    Path("stability.json").write_text(json.dumps(out, allow_nan=False, indent=2) + "\n")
    for k in ("raw", "hermitian"):
        print(k, out[k]["min_chain_z"], out[k]["hill"])
    print(out["ratio_rhat"], out["ratio_ess"])
