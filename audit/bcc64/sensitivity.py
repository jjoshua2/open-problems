"""Check the stability of paired estimates without tuning or dropping data."""

import json
from pathlib import Path

import numpy as np
from qrec_verify import stats
from report import paired


def influence(e, l, sign):
    """Influence of one row, including the derivative of the estimated normalization."""
    d = l - l[0]
    a = sign * np.exp(d - d.max(axis=(1, 2), keepdims=True))

    def avg(x):
        return x.mean((1, 2), keepdims=True)

    r = a / np.sqrt(avg(a**2))
    w = r**2
    raw = w * (e - avg(w * e)) - (e[0] - e[0].mean())
    cross = r * (e - e[0])
    correction = cross - avg(cross) - 0.5 * avg(cross) * (w - 1)
    return raw, raw - correction


def check(x):
    return {
        "rhat": stats.rhat(x)["rhat"],
        "hill_sqrt_n": stats.hill_alpha(x, int(np.sqrt(x.size))),
        "max_row_shift": abs(x).max() / x.size,
        **stats.sigma_estimates(x),
    }


def run():
    r = np.load("series.npz", allow_pickle=False)
    report = json.loads(Path("paired.json").read_text())
    names = report["states"]
    z = [np.load("test-" + k + ".npz", allow_pickle=False) for k in names[1:]]
    assert all(str(a["bank"]) == report["bank"] == str(r["test_sha256"]) for a in z)
    e, l, t, g = np.stack([r["rows"][:, 1::2, :4]] + [a["rows"] for a in z]).transpose(
        3, 0, 2, 1
    )
    sign = np.stack([np.ones_like(e[0])] + [a["phase"].T for a in z])
    np.testing.assert_allclose(
        paired(e, l, t - g, sign)["delta"], report["all"]["delta"], atol=1e-10, rtol=0
    )
    out = {}
    for which, x in zip(["raw", "adjusted"], influence(e, l, sign), strict=True):
        out[which] = {k: check(x[i]) for i, k in enumerate(names) if i}
    for k, j in [("early", slice(None, 96)), ("late", slice(96, None))]:
        part = paired(e[:, :, j], l[:, :, j], (t - g)[:, :, j], sign[:, :, j])
        out[k] = {
            name: {key: part[key][i][:2] for key in ("delta", "se")}
            for i, name in enumerate(names)
            if i
        }
    Path("sensitivity.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run()
