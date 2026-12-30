"""Split and restore the BCC archive in four valid time slices."""

from pathlib import Path
import hashlib
import sys
import numpy as np

keys = ["ql", "accept", "rows", "signs"]


def sha(a):
    return hashlib.sha256(a.tobytes()).hexdigest()


def pack(path, folder):
    d = dict(np.load(path, allow_pickle=False))
    assert int(d["seed"]) == 1006421 and d["ql"].shape == (2048, 32, 2)
    assert d["rows"].shape == (512, 2, 32, 4) and d["signs"].shape == (512, 32)
    assert d["accept"].shape == (2048, 2)
    block = {k: np.split(d.pop(k), 4) for k in keys}
    for i in range(4):
        np.savez_compressed(
            folder / f"blocks-{512 * i:04}.npz",
            first=512 * i,
            **{k: a[i] for k, a in block.items()},
        )
    np.savez_compressed(
        folder / "long-meta.npz",
        **d,
        hashes=[sha(np.concatenate(a)) for a in block.values()],
    )
    recover = unpack(folder)
    original = dict(np.load(path, allow_pickle=False))
    assert original.keys() == recover.keys()
    for k, x in original.items():
        np.testing.assert_array_equal(x, recover[k])


def unpack(folder):
    d = dict(np.load(folder / "long-meta.npz", allow_pickle=False))
    chunks = [
        dict(np.load(folder / f"blocks-{512 * i:04}.npz", allow_pickle=False))
        for i in range(4)
    ]
    assert [int(x["first"]) for x in chunks] == list(range(0, 2048, 512))
    for k, v in zip(keys, d.pop("hashes"), strict=True):
        a = np.concatenate([x[k] for x in chunks])
        assert v == sha(a)
        d[k] = a
    return d


if __name__ == "__main__":
    if sys.argv[1] == "pack":
        pack(Path("pilot.npz"), Path(sys.argv[2]))
    elif sys.argv[1] == "restore":
        with open("pilot.npz", "xb") as f:
            np.savez_compressed(f, **unpack(Path(sys.argv[2])))
    else:
        raise ValueError(sys.argv[1])
