"""Export P200 as a JAX parameter tree and generate independent input checks.

Supply the sibling hchain-102-multiplets directory on PYTHONPATH.
"""

import argparse
import json
import tempfile
from pathlib import Path

import numpy as np
from born import draw
from spin_check import blocks, load_sz


def encode(tables):
    # Keep NO padded matrices in the parameter tree. Each physically present
    # block is stored once, regardless of its size, location or norm.
    values = []
    count = 0
    size = len(tables)
    lookup = np.zeros((size, 9, 9, 4, 3), dtype=np.int32)
    for i, data in enumerate(tables):
        for (charge, z, p, q), a in sorted(data.items()):
            if abs(charge - i) > 4 or abs(z) > 4 or max(a.shape) > 62:
                raise ValueError("Outside P200 dimensions, refusing to truncate")
            loc = (i, charge - i + 4, z + 4, (3 * p - q) // 2)
            if lookup[loc][1]:
                raise ValueError("duplicate sector")
            lookup[loc] = (count, *a.shape)
            values.append(a.ravel())
            count += a.size
    return dict(values=np.concatenate(values), lookup=lookup)


def reference(tables, x):
    """Contract right-to-left. Count all occupied-mode permutation inversions."""
    n = len(tables)
    permutation = np.column_stack((np.arange(n) + n, np.arange(n))).ravel()
    logpsi = np.empty(len(x), dtype=np.complex128)
    for b, row in enumerate(x):
        dn, up = row[:n], row[n:]
        charge, z = n, 0
        logabs, v = 0.0, np.ones(1)
        for i in reversed(range(n)):
            p, q = int(up[i] + dn[i]), int(up[i] - dn[i])
            charge, z = charge - p, z - q
            a = tables[i].get((charge, z, p, q))
            if a is None:
                logpsi[b] = -np.inf
                break
            v = a @ v
            peak = np.abs(v).max()
            if peak == 0:
                logpsi[b] = -np.inf
                break
            v /= peak
            logabs += np.log(peak)
        else:
            assert (charge, z) == (0, 0) and len(v) == 1
            ids = permutation[row[permutation].astype(bool)]
            inversions = np.triu(ids[:, None] > ids[None, :]).sum()
            negative = bool(v[0] < 0) ^ bool(inversions % 2)
            logpsi[b] = complex(logabs, np.pi if negative else 0.0)
    return logpsi


def main(directory, out):
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        dim, state = load_sz(directory, "P200", Path(tmp))
        if dim != 200:
            raise ValueError("Expected 200 multiplets")
        samples, logp, _ = draw(state, 512, seed=734)
        n = len(state.tensors)
        tables = [blocks(t, i, n) for i, t in enumerate(state.tensors)]
        params = encode(tables)
        np.savez(out / "amplitudes.npz", **params)
        # Balanced uniform starts and one occupied-to-empty same-spin hop per draw.
        rng = np.random.default_rng(735)
        starts = (rng.random((2048, 2, n)).argsort(axis=-1) < n // 2).reshape(-1, 2 * n)
        hops = samples.copy()
        for row in hops:
            sub = row.reshape(2, n)[rng.integers(2)]
            (
                sub[rng.choice(np.flatnonzero(sub))],
                sub[rng.choice(np.flatnonzero(1 - sub))],
            ) = 0, 1
        x = np.concatenate((samples, hops, starts)).astype(np.int8)
        assert (x.reshape(-1, 2, n).sum(axis=-1) == n // 2).all()
        y = reference(tables, x)
        np.testing.assert_allclose(2 * y[: len(samples)].real, logp, atol=2e-11, rtol=0)
        finite = np.isfinite(y.real)
        np.savez(out / "finite_check.npz", x=x[finite], logpsi=y[finite])
        np.savez(out / "support_check.npz", x=x, logpsi=y)
        print(
            json.dumps(
                dict(
                    blocks=sum(map(len, tables)),
                    coefficients=len(params["values"]),
                    bytes=(out / "amplitudes.npz").stat().st_size,
                )
            )
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    main(args.directory, args.out)
