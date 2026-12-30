"""Qualify the actual native build on previous independent positions."""

from pathlib import Path
import json
import sys
import numpy as np
from engine import Engine
from states30 import load, root
from frozen import digest
from validate30 import check


def run(family):
    rs, names, archive = {
        "bcc": (100, ["parent", "joint"], "extreme.npz"),
        "fcc": (30, ["parent", "robust"], "extreme-production.npz"),
    }[family]
    if family == "fcc":
        from prepare136 import validate

        validate()
        assert json.loads(Path("probe.json").read_text())["passed"]
    old = Path(__file__).resolve().parents[1] / "gas-warm" / family / archive
    x = np.load(old)["x"]
    assert x.shape == (2, 192 if family == "bcc" else 408)
    I, m = load(rs)
    E = Engine(I, m["parent"], "double")
    binary = digest(E.lib._name)
    if family == "fcc":
        assert binary == json.loads(Path("probe.json").read_text())["binary"]
    check(rs, names, positions=x, output="native.json")
    out = json.loads(Path("native.json").read_text())
    assert np.shape(list(out["errors"].values())) == (2, 2, 6)
    out.update(
        passed=True,
        binary=binary,
        engine=digest(root / "train/engine.cpp"),
        state=digest(root / "state.py"),
        archive=digest(old),
        trial=digest(names[1] + ".npz"),
    )
    Path("native.json").write_text(json.dumps(out, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    run(sys.argv[1])
