"""Build both trials and check the same three packaged probes as the prior failure."""

import json
from pathlib import Path
import numpy as np
from engine import Engine
from states30 import load
from bounded import inspect, old, digest, limits
from robust import fit_data
from validate30 import check


def prepare():
    data = fit_data()
    assert data == json.loads(Path("fit.json").read_text())
    I, m = load(30)
    p = m["parent"]
    E = Engine(I, p, "double")
    probe = json.loads(Path("probe.json").read_text())
    assert probe["passed"] and digest(E.lib._name) == probe["binary"]
    np.testing.assert_array_equal(np.load(old / "basis.npz")["q"], p["cq"].ravel())
    x = np.load(old / "known136.npz")["x"]
    names = []
    for k, f in data["arms"].items():
        q = {**p, "cq": p["cq"] + np.array(f["delta"]).reshape(p["cq"].shape)}
        fixture = inspect(E, q, x)
        print(k, fixture, flush=True)
        f["condition"] = fixture
        if f["safe"] and fixture["safe"]:
            np.savez_compressed(k + ".npz", **q)
            f["sha"] = digest(k + ".npz")
            names.append(k)
    assert "robust" in names
    data["names"] = names
    Path("models.json").write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")
    check(30, names, positions=x[:3], output="numerics.json")
    validate()


def validate():
    data = json.loads(Path("models.json").read_text())
    parent = json.loads((old / "check-parent.json").read_text())
    d = json.loads(Path("numerics.json").read_text())
    assert d["rs"] == 30 and d["positions_sha256"] == parent["positions_sha256"]
    names = data["names"]
    assert set(names) == set(d["errors"]) and "robust" in names
    for k in names:
        v = data["arms"][k]
        assert v["safe"] and v["condition"]["safe"] and digest(k + ".npz") == v["sha"]
    for a in [*parent["errors"].values(), *d["errors"].values()]:
        assert np.shape(a) == (3, 6) and (np.abs(a) < limits).all()
    return data


if __name__ == "__main__":
    prepare()
