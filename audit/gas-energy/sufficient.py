"""Independent chain-level arithmetic for the raw estimates and deletion standard errors."""

import json
from pathlib import Path
import sys
import numpy as np
from read_energy import bank, liquid, read, BCC, SCREEN, CONFIRM


def contrast(a, b, sign):
    n = a.shape[1]
    w = np.exp(2 * (b[:, :, 1] - a[:, :, 1]))
    s = np.stack([a[:, :, 0].mean(0), w.mean(0), (w * b[:, :, 0]).mean(0)], 1)

    def diff(v):
        x, y, z = v.mean(0)
        return sign * (x - z / y)

    jack = np.array([diff(np.delete(s, i, axis=0)) for i in range(n)])
    return dict(chains=s.tolist(), value=diff(s), se=jack.std() * np.sqrt(n - 1))


def run(cell):
    report = read("report.json")
    saved = {}
    if cell == "bcc":
        for seed, k, sign in zip(BCC, ["parent", "joint"], [1, -1]):
            _, d = bank(seed)
            own = d["rows"][:, :, 0].mean(0)
            v = contrast(d["rows"][3::4], d["other"], sign)
            v["direct"] = own.tolist()
            ref = report[k]["cross"]["all"]["gain"]
            np.testing.assert_allclose(
                [own.mean(), own.std(ddof=1) / np.sqrt(64)],
                report[k]["direct"]["energy"],
                atol=1e-9,
                rtol=0,
            )
            np.testing.assert_allclose(
                [v["value"], v["se"]], [ref["raw"], ref["se"]], atol=1e-9, rtol=0
            )
            saved[k] = v
    else:
        rows, _, _, _ = liquid(CONFIRM if cell == "fcc" else SCREEN)
        v = contrast(*rows, 1)
        ref = report["summary"]["contrasts"]["all"]["gain"]
        np.testing.assert_allclose(
            [v["value"], v["se"]], [ref["raw"], ref["se"]], atol=1e-9, rtol=0
        )
        saved["parent"] = v
    Path("chains.json").write_text(json.dumps(saved, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run(sys.argv[1])
