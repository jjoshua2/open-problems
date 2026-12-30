"""Independent x64 checks at influential samples, without changing the estimates."""

import hashlib
import sys
import json
from pathlib import Path
import numpy as np
from sensitivity import influence


def select(family):
    if family == "bcc":
        data = dict(np.load("pilot.npz"))
        x = np.load("positions.npz")["x"]
        assert x.shape == (256, 24, 192)
        e, l = data["rows"].transpose(3, 1, 2, 0)[:2]
        s = np.stack([np.ones_like(e[0]), data["signs"].T])
        order = data["ql"][3::4, :, 0]
        risk = abs(order - order.mean())
    else:
        data = dict(np.load("fresh.npz"))
        x = np.load("sample.npz")["x"]
        e, l, s = data["rows"].transpose(3, 0, 2, 1)[:3]
        s = s * s[:1]
        risk = data["condition"].max(0)
    assert str(data["positions"]) == hashlib.sha256(x.tobytes()).hexdigest()
    impact = abs(influence(e, l, s)[0][1].T)
    assert impact.shape == risk.shape
    ids = np.unique([risk.argmax(), impact.argmax()])
    np.savez_compressed(
        "extreme.npz",
        index=ids,
        x=x.reshape(-1, x.shape[-1])[ids],
        shape=risk.shape,
        risk=risk.ravel()[ids],
        impact=impact.ravel()[ids],
    )
    print("stress", family, ids, flush=True)


def probe(family):
    from validate30 import check

    rs, names = (
        (100, ["joint", "parent"])
        if family == "bcc"
        else (30, ["robust", "ordinary", "parent"])
    )
    x = np.load("extreme.npz")["x"]
    check(rs, names, positions=x, output="stress.json")
    z = json.loads(Path("stress.json").read_text())
    print(
        "maximum absolute discrepancies", np.abs(list(z["errors"].values())).max((0, 1))
    )


if __name__ == "__main__":
    family = sys.argv[1]
    assert family in ("bcc", "fcc")
    if "--select" in sys.argv:
        select(family)
    probe(family)
