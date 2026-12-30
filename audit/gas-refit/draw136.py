"""Draw exactly one independent candidate bank after the unchanged x64 checks."""

import json
from pathlib import Path

import numpy as np
from bounded import condition, digest, limits, old
from fccfit import draw, now, save, score


def preflight():
    g = json.loads(Path("check-refit.json").read_text())
    m = json.loads(Path("bounded.json").read_text())
    c = json.loads((old / "check-parent.json").read_text())
    assert c["positions_sha256"] == g["positions_sha256"] and g["rs"] == 30
    for a in [g["errors"]["refit"], c["errors"]["parent"]]:
        assert np.shape(a) == (3, 6) and (np.abs(a) < limits).all()
    assert m["fit"]["passes"] and m["bounded"]["safe"] and m["parent"]["safe"]
    assert m["sha256"] == digest("refit.npz") and m["source"] == digest(
        old / "basis.npz"
    )
    return m["sha256"]


def run():
    from engine import Engine
    from states30 import load

    sha = preflight()
    I, m = load(30)
    p = m["parent"]
    trial = dict(np.load("refit.npz", allow_pickle=False))
    E = Engine(I, p, "double")
    t = now()
    x, meta = draw(E, trial, 1363003, 64, t, chains=24)
    save("private136", x=x, sha=sha, **meta)
    t1 = now()
    rows = []
    for k in range(0, 64, 8):
        z = x[k * 24 : (k + 8) * 24]
        pair = []
        for w in (trial, p):
            v = score(E, w, z, chains=24)
            pair.append(v)
        rows.append(np.stack(pair))
        print("paired observations", k + 8, round(now() - t, 1), flush=True)
    pairs = np.concatenate(rows, axis=1)
    assert pairs.shape == (2, 64, 24, 5)
    t2 = now()
    condition_rows = []
    for w, v in zip((trial, p), pairs, strict=True):
        l, s, _, O = E.run(w, x, 2)
        np.testing.assert_allclose(l, v[:, :, 1].ravel(), rtol=0, atol=1e-7)
        np.testing.assert_array_equal(s, v[:, :, 2].ravel())
        condition_rows.append(condition(w["cq"], O[:, E.where["cq"]]).reshape(64, 24))
    save(
        "reverse",
        rows=pairs,
        condition=condition_rows,
        sha=sha,
        sampling_seconds=t1 - t,
        energy_seconds=t2 - t1,
        elapsed=now() - t,
        **meta,
    )
    print(
        "seconds",
        now() - t,
        "max conditions",
        np.max(condition_rows, axis=(1, 2)),
        flush=True,
    )


if __name__ == "__main__":
    run()
