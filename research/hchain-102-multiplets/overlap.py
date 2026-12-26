"""Compare two spin-projected MPS in the same Löwdin basis without sampling."""

import sys
import tempfile
from pathlib import Path
from spin_check import load_sz, blocks, add
import numpy as np


def load(folder, tag):
    with tempfile.TemporaryDirectory() as temp:
        dim, state = load_sz(Path(folder), tag, Path(temp))
        # Copy out the sector arrays before the next block2 initialization.
        return [
            {key: m.copy() for key, m in blocks(t, i, 102).items()}
            for i, t in enumerate(state.tensors)
        ]


def inner(a, b):
    env = {(0, 0): np.ones((1, 1))}
    for left, right in zip(a, b, strict=True):
        step = {}
        for key, v in left.items():
            N, z, p, q = key
            if (N, z) in env and key in right:
                add(step, (N + p, z + q), v.T @ env[N, z] @ right[key])
        env = step
    return float(env[102, 0][0, 0])


if __name__ == "__main__":
    a = load(*sys.argv[1:3])
    b = load(*sys.argv[3:5])
    x, y = inner(a, a), inner(b, b)
    if max(abs(x - 1), abs(y - 1)) > 2e-8:
        raise ValueError((x, y))
    p = inner(a, b) ** 2 / (x * y)
    if not 0 <= p <= 1 + 1e-12:
        raise ValueError(p)
    print(sys.argv[2], sys.argv[4], x, y, p, sep=",")
