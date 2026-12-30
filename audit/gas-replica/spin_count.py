"""Secondary short-range spin diagnostic. Counts each distinct pair once."""

from pathlib import Path
import sys
import json
import numpy as np
from ratio_report import data, signed, summary, balance
from stress import coordinates


def count(x, box, points, nup):
    n = x.shape[-1] // 3
    i, j = np.triu_indices(n, 1)
    w = np.where((i < nup) == (j < nup), -1, 1)
    z = x.reshape(-1, n, 3) / 30
    out = []
    for k in range(0, len(z), 16):
        a = z[k : k + 16]
        d = a[:, i] - a[:, j]
        hit = np.zeros(d.shape[:2], bool)
        for c in points:
            u = d - c
            u -= box * np.rint(u / box)
            hit |= np.einsum("...i,...i->...", u, u) < 4
        out.extend(hit @ w)
    return np.array(out).reshape(x.shape[:-1])


def collect():
    from state import Cell

    cell = Cell("fcc", 136)
    chunks = []
    keys = [f"ratio-{j:03d}" for j in range(0, 160, 40)]
    for key in keys:
        x = coordinates(key)
        d = count(x, cell.box, cell.points, 85)
        i, j = np.triu_indices(136, 1)
        y = x[:, 0, 0].reshape(-1, 136, 3) / 30
        sq = cell.nearest(y[:, i] - y[:, j], np)[1]
        np.testing.assert_array_equal(
            (sq < 4) @ np.where((i < 85) == (j < 85), -1, 1), d[:, 0, 0]
        )
        chunks.append(d)
    np.savez_compressed(
        "spin.npz",
        box=cell.box,
        points=cell.points,
        d=np.concatenate(chunks, axis=1),
        hashes=[str(np.load(k + ".npz")["positions"]) for k in keys],
    )


def run():
    a = np.load("spin.npz")
    d = a["d"]
    np.testing.assert_array_equal(
        a["hashes"],
        [str(np.load(f"ratio-{j:03d}.npz")["positions"]) for j in range(0, 160, 40)],
    )
    _, f, *_ = data()
    r = signed(f)
    assert d.shape == r.shape
    out = dict(paired=balance(*d))
    for name, x, y in zip(["control", "exchange"], d, r):
        out[name] = dict(
            full=summary(x),
            halves=balance(*np.split(x, 2)),
            corr_chain_means=np.corrcoef(x.mean(0), y.mean(0))[0, 1],
            corr_samples=np.corrcoef(x.ravel(), y.ravel())[0, 1],
        )
    Path("spin.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(out["paired"])
    for k in ["control", "exchange"]:
        print(k, out[k]["full"]["rhat"], out[k]["halves"], out[k]["corr_chain_means"])


if __name__ == "__main__":
    if "--select" in sys.argv:
        collect()
    run()
