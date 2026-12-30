"""Test frozen FCC directions on the same new parent positions. Never trim rows."""

import json
from pathlib import Path
import numpy as np
from engine import Engine
from states30 import load
from bounded import condition, digest
from fccfit import draw, now, save, score
from prepare136 import validate


def run():
    models = validate()
    names = ["parent"] + models["names"]
    I, m = load(30)
    p = m["parent"]
    E = Engine(I, p, "double")
    assert digest(E.lib._name) == json.loads(Path("probe.json").read_text())["binary"]
    n, b = (32, 96) if models["arms"]["robust"]["gate"] else (16, 32)
    t = now()
    x, meta = draw(E, p, 1363011, b, t, chains=n)
    save("sample", x=x, **meta)
    sampling = now() - t
    rows = []
    risk = []
    seconds = []
    for k in names:
        u = now()
        w = p if k == "parent" else dict(np.load(k + ".npz"))
        v = score(E, w, x, chains=n)
        l, s, _, o = E.run(w, x, 2)
        np.testing.assert_allclose(l, v[:, :, 1].ravel(), atol=1e-7, rtol=0)
        np.testing.assert_array_equal(s, v[:, :, 2].ravel())
        c = condition(w["cq"], o[:, E.where["cq"]]).reshape(b, n)
        assert np.isfinite(c).all()
        rows.append(v)
        risk.append(c)
        seconds.append(now() - u)
        print(k, seconds[-1], c.max(), flush=True)
    save(
        "fresh",
        rows=rows,
        condition=risk,
        names=names,
        seconds=seconds,
        sampling=sampling,
        hashes=[models["arms"][k]["sha"] for k in names[1:]],
        **meta,
    )


if __name__ == "__main__":
    run()
