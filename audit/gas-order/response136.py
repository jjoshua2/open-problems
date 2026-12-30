"""Extract parent response on the spent 1536-row trial bank. No new observations."""

import hashlib
import json
import time
from pathlib import Path
import numpy as np
from engine import Engine
from bounded import digest
from states30 import load


def response():
    t = time.monotonic()
    src = Path(__file__).resolve().parents[1] / "gas-refit/fcc"
    v = dict(np.load(src / "reverse.npz"))
    y = dict(np.load("private136.npz"))
    assert int(y["seed"]) == int(v["seed"]) == 1363003
    x = y["x"]
    assert (
        x.shape == (1536, 408)
        and str(v["positions"]) == hashlib.sha256(x.tobytes()).hexdigest()
    )
    assert str(y["sha"]) == str(v["sha"]) == digest(src / "refit.npz")
    I, m = load(30)
    p = m["parent"]
    E = Engine(I, p, "double")
    check = json.loads(Path("probe.json").read_text())
    assert check["passed"] and check["binary"] == digest(E.lib._name)
    a, b = v["rows"].reshape(2, -1, 5)
    l, s, _, o = E.run(p, x, 2)
    np.testing.assert_allclose(l, b[:, 1], atol=1e-7, rtol=0)
    np.testing.assert_array_equal(s, b[:, 2])
    z = o[:, E.where["cq"]]
    diff = (np.load(src / "refit.npz")["cq"] - p["cq"]).ravel()
    r = a[:, 2] * s * np.exp(a[:, 1] - l)
    err = np.max(np.abs(1 + z @ diff - r))
    assert err < 1e-7
    np.savez_compressed(
        "response.npz",
        O=z.reshape(64, 24, 12),
        positions=v["positions"],
        seed=v["seed"],
        error=err,
        seconds=time.monotonic() - t,
    )
    print("response", err, time.monotonic() - t)


if __name__ == "__main__":
    response()
