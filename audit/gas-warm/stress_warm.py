"""Cross-check dominant observations. None is removed from any estimate."""

import hashlib
import json
import sys
from pathlib import Path
import numpy as np
from frozen import terms


def sha(x):
    return hashlib.sha256(x.tobytes()).hexdigest()


def risks(family, data):
    if family == "mixed":
        assert data["rows"].shape == (2, 128, 5)
        return dict(energy=abs(data["rows"][:, :, 0] + 22654.98))
    if family == "production":
        a = data["rows"]
        assert a.shape == (2, 32, 32, 5)
        cal = json.loads(Path("fcc-plan.json").read_text())
        p, q = a[:, :, :, [0, 1, 3, 4]]
        _, impact, z = terms(p, q, a[0, :, :, 2] * a[1, :, :, 2], -1, cal["scale"])
        return dict(
            impact=abs(impact[None]),
            energy=abs(p[None, :, :, 0] - cal["energy_center"]),
            kinetic=abs(z["kinetic"][None]),
            hermitian=abs(z["hermitian"][None]),
        )
    cal = json.loads(Path(family + "-plan.json").read_text())
    if family == "bcc":
        p, q = data["rows"].transpose(1, 0, 2, 3)
        raw, impact, z = terms(p, q, data["signs"], 1, cal["scale"])
        order = data["ql"][3::4, :, 0]
        assert order.shape == (512, 32)
        adj = impact - cal["coefficients"]["hermitian"] * z["hermitian"]
        return dict(
            impact=abs(impact[None]),
            adjusted=abs((adj - adj.mean())[None]),
            order=abs(order - order.mean())[None],
        )
    assert data["rows"].shape == (2, 2, 32, 24, 5)
    v = []
    for a in data["rows"].transpose(1, 0, 2, 3, 4):
        p, q = a[:, :, :, [0, 1, 3, 4]]
        _, impact, z = terms(p, q, a[0, :, :, 2] * a[1, :, :, 2], -1, cal["scale"])
        v.append(
            [
                abs(impact),
                abs(p[:, :, 0] - cal["energy_center"]),
                abs(z["kinetic"]),
                abs(z["hermitian"]),
            ]
        )
    return dict(zip(("impact", "energy", "kinetic", "hermitian"), np.swapaxes(v, 0, 1)))


def indices(measures):
    # Keep one maximum per test per arm, before deduplicating.
    return {
        k: [int(x.argmax() + i * x.size) for i, x in enumerate(a)]
        for k, a in measures.items()
    }


def select(family, tag):
    data = dict(
        np.load(
            dict(bcc="pilot", fcc="paired", mixed="mixed", production="production")[
                family
            ]
            + ".npz"
        )
    )
    x = np.load(
        family + "-pos.npz" if family in ("production", "mixed") else "positions.npz"
    )["x"]
    assert str(data["positions"]) == sha(x)
    measures = risks(family, data)
    shp = next(iter(measures.values())).shape
    assert (
        x.shape[:-1] if family not in ("bcc", "production") else (1, *x.shape[:-1])
    ) == shp
    ids = indices(measures)
    unique = np.unique(list(ids.values()))
    np.savez_compressed(
        "extreme" + tag + ".npz",
        index=unique,
        shape=shp,
        x=x.reshape(-1, x.shape[-1])[unique],
        **ids,
    )
    print(family, ids, unique, flush=True)


def probe(family, tag):
    from validate30 import check

    rs, names = dict(
        bcc=(100, ["joint", "parent"]),
        fcc=(30, ["robust", "parent"]),
        mixed=(30, ["parent"]),
        production=(30, ["robust", "parent"]),
    )[family]
    x = np.load("extreme" + tag + ".npz")["x"]
    output = "stress" + tag + ".json"
    check(rs, names, positions=x, output=output)
    z = json.loads(Path(output).read_text())
    assert z["positions_sha256"] == sha(x)
    print(
        "maximum absolute discrepancies", np.abs(list(z["errors"].values())).max((0, 1))
    )


if __name__ == "__main__":
    family = sys.argv[1]
    tag = "-" + family if family in ("production", "mixed") else ""
    if "--select" in sys.argv:
        select(family, tag)
    probe(family, tag)
