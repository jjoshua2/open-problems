"""Independently verify fixed extreme rows, without deleting or refitting any."""

import hashlib
import sys

import numpy as np
from sensitivity import influence


def digest(a):
    return hashlib.sha256(a.tobytes()).hexdigest()


def select(family):
    if family == "fcc":
        d = dict(np.load("reverse.npz", allow_pickle=False))
        x = np.load("private136.npz", allow_pickle=False)["x"]
        assert digest(x) == str(d["positions"])
        v = d["rows"]
        e, l, sg = v.transpose(3, 0, 2, 1)[:3]
        sg = sg * sg[0]
        risk = d["condition"].max(axis=0)
    elif family == "direct":
        blocks = [
            dict(np.load(f"back-{i:03}.npz", allow_pickle=False)) for i in range(0, 320, 64)
        ]
        x = np.load("direct.npz", allow_pickle=False)["x"]
        for b in blocks:
            j = int(b["first"])
            assert digest(x[j : j + 64]) == str(b["positions"])
        v = np.concatenate(
            [np.stack([b["trial"][:, :, :4], b["rows"]]) for b in blocks], axis=1
        )
        e, l = v.transpose(3, 0, 2, 1)[:2]
        sg = np.stack([np.ones_like(e[0]), np.concatenate([b["signs"] for b in blocks]).T])
        risk = abs(e - e.mean((1, 2), keepdims=True)).max(axis=0).T
        x = x.reshape(-1, 192)
    else:
        blocks = [
            dict(np.load(f"joint-{i:03}.npz", allow_pickle=False)) for i in range(0, 256, 32)
        ]
        x = np.load("fresh.npz", allow_pickle=False)["x"]
        for b in blocks:
            j = int(b["first"])
            assert digest(x[j : j + 32]) == str(b["positions"])
        v = np.concatenate(
            [np.stack([b["base"][:, :, :4], b["rows"][0]]) for b in blocks], axis=1
        )
        e, l = v.transpose(3, 0, 2, 1)[:2]
        sg = np.stack([np.ones_like(e[0]), np.concatenate([b["signs"][0] for b in blocks]).T])
        risk = abs(e - e.mean((1, 2), keepdims=True)).max(axis=0).T
        x = x.reshape(-1, 192)
    raw = abs(influence(e, l, sg)[0][1].T)
    ids = np.unique([np.argmax(risk), np.argmax(raw)])
    np.savez_compressed(
        "extreme-direct.npz" if family == "direct" else "extreme.npz",
        index=ids,
        shape=risk.shape,
        x=x[ids],
        risk=risk.ravel()[ids],
        influence=raw.ravel()[ids],
    )
    print("fixed rows", ids, flush=True)


def check(family):
    from validate30 import check

    data = np.load(
        "extreme-direct.npz" if family == "direct" else "extreme.npz", allow_pickle=False
    )
    rs, names = (30, ["refit", "parent"]) if family == "fcc" else (100, ["joint", "parent"])
    check(
        rs,
        names,
        positions=data["x"],
        output="stress-direct.json" if family == "direct" else "stress.json",
    )


if __name__ == "__main__":
    family = sys.argv[1]
    assert family in ("bcc", "fcc", "direct")
    if "--select" in sys.argv:
        select(family)
    check(family)
