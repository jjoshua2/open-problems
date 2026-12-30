"""Verify the frozen variants and generate a fresh, disjoint parent bank."""

import hashlib
import json
from pathlib import Path

import numpy as np
from bank import sample
from states30 import here, load


def check():
    meta = json.loads(Path("train100.json").read_text())
    for name, h in meta["arms"].items():
        assert h["sha256"] == hashlib.sha256(Path(name + ".npz").read_bytes()).hexdigest()
    orig = json.loads((here / "bcc/check-parent.json").read_text())
    check = json.loads(Path("check-joint.json").read_text())
    assert check["rs"] == orig["rs"] == 100
    assert check["positions_sha256"] == orig["positions_sha256"]
    assert set(check["errors"]) == set(meta["arms"]) == {"joint", "matched", "motion"}
    for rows in [*check["errors"].values(), orig["errors"]["parent"]]:
        assert (
            np.shape(rows) == (3, 6)
            and (np.abs(rows) < [1e-6, 1e-6, 1e-4, 1e-4, 1e-4, 1e-4]).all()
        )


if __name__ == "__main__":
    check()
    i, m = load(100)
    sample("fresh", m["parent"], 1006404, 48, 256, instance=i)
