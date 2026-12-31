"""Recompute the most extreme untrimmed energy against the packaged state."""

import json
import sys
from pathlib import Path

import numpy as np
from engine import Engine
from opposed import CELL, RS, I, N, sha
from validate30 import check

r = json.loads(Path("report274.json").read_text())
v = r["extreme"]
root = Path("banks") / ("refit-" + str(v["seed"]))
if "--archived" in sys.argv:
    x = np.load("extreme274.npz")["x"]
    path = Path(CELL + ".npz")
else:
    raw = np.load(root / (str(v["seed"]) + "-positions.npy"))
    x = raw[v["time"], v["chain"]].reshape(1, -1)
    np.savez_compressed("extreme274.npz", x=x)
    path = root / (CELL + ".npz")
assert sha(path) == r["arms"][0]["model"]
p = dict(np.load(path))
E = Engine(I, p, "double")
e, l, s, lap, g = E.energy(p, x)
sc = 5e5 / (N * RS**2)
z = np.stack([e * 1e6 / N, l, s, -(lap + g) * sc, g * sc], -1)[0]
np.testing.assert_allclose(z, v["row"], atol=1e-5, rtol=0)
check(
    RS,
    ["refit"],
    positions=x,
    output="stress274.json",
    fixture=(I, {"parent": p, "refit": p}),
)
