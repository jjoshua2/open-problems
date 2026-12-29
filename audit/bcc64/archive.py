"""Write the small, position-free parent series for auditing and a replay manifest."""

import hashlib
import json
from pathlib import Path

import numpy as np


def archive():
    with np.load("fit.npz", allow_pickle=False) as f:
        x = f["x"]
        assert x.shape == (192, 64, 192)
        meta = {k: f[k] for k in f.files if k != "x"}
        meta["positions_sha256"] = hashlib.sha256(x.tobytes()).hexdigest()
        meta["test_sha256"] = hashlib.sha256(x[:, 1::2].tobytes()).hexdigest()
        np.savez_compressed("series.npz", **meta)
    out = {}
    for end in [32, 64, 96, 128, 160, 192]:
        data = (
            json.loads(Path("status" + str(end) + ".json").read_text())
            if Path("status" + str(end) + ".json").exists()
            else None
        )
        if data:
            q = data["combined"]["diagnostics"]
            out[str(end)] = {
                "seconds": data["seconds"],
                "mean": q["mean"],
                "se": data["combined"]["energy"][1],
                "start_z": data["start_z"],
                "status": q["status"],
                "e_rhat": q["values"]["e_rhat"],
                "logabs_rhat": q["values"]["logabs_rhat"],
                "kinetic_z": data["combined"]["kinetic"]["value"],
            }
    if out:
        Path("prefixes.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    archive()
