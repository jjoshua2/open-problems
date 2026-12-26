"""Export real H102 amplitudes from the untruncated Sz expansion of a checkpoint."""

import argparse
import json
import tempfile
from pathlib import Path

import numpy as np
from born import draw
from pack_amplitudes import reference
from spin_check import blocks, load_sz

PEAKS = {"P200": 200, "P256": 256, "P320": 320, "G320": 375, "HG320": 375, "HS320": 379}


def encode(tables):
    # Independent radii in the two conserved quantities. Center the lookup on zero.
    n = len(tables)
    dn = max(abs(i - N) for i, data in enumerate(tables) for N, _, _, _ in data)
    dz = max(abs(z) for data in tables for _, z, _, _ in data)
    width = max(max(a.shape) for data in tables for a in data.values())
    table = np.zeros((n, 2 * dn + 1, 2 * dz + 1, 4, 3), dtype=np.int32)
    count = sum(a.size for data in tables for a in data.values())
    if count > np.iinfo(np.int32).max:
        raise OverflowError("int32 lookup offsets insufficient")
    values = np.empty(count, dtype=np.float64)
    offset = 0
    for i, data in enumerate(tables):
        for (N, z, p, q), a in sorted(data.items()):
            loc = (i, N - i + dn, z + dz, (3 * p - q) // 2)
            if table[loc][1] or a.dtype != np.float64 or not a.size:
                raise ValueError("Duplicate or invalid sector")
            table[loc] = (offset, *a.shape)
            values[offset : offset + a.size] = a.ravel()
            offset += a.size
    return {"values": values, "lookup": table, "lane": np.arange(width, dtype=np.int32)}


def boundaries(tables):
    """Construct full paths through both extremes of charge and spin and max width."""
    # Keep one minimum-prefix-imbalance path per bond sector in each direction.
    n = len(tables)
    paths = [{(0, 0): (0, ())}]
    for i, data in enumerate(tables):
        step = {}
        for N, z, p, q in data:
            if (N, z) not in paths[-1]:
                continue
            cost, path = paths[-1][N, z]
            right = N + p, z + q
            score = cost + (N - i) ** 2 + z**2
            entry = score, path + ((3 * p - q) // 2,)
            step[right] = min(entry, step.get(right, entry))
        paths.append(step)
    suffix = {(n, 0): (0, ())}
    best = {}
    for i in reversed(range(n)):
        step = {}
        for (N, z, p, q), a in tables[i].items():
            if (N, z) not in paths[i] or (N + p, z + q) not in suffix:
                continue
            cost, tail = suffix[N + p, z + q]
            entry = cost + (N - i) ** 2 + z**2, ((3 * p - q) // 2,) + tail
            step[N, z] = min(entry, step.get((N, z), entry))
            left, path = paths[i][N, z]
            for key, size in enumerate((N - i, i - N, z, -z, max(a.shape))):
                candidate = -size, left + entry[0], path + entry[1]
                best[key] = min(candidate, best.get(key, candidate))
        suffix = step
    labels = np.asarray([best[j][2] for j in range(5)], dtype=np.int8)
    return np.concatenate((labels >> 1, labels & 1), axis=1)


def main(directory, tag, out):
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        dim, state = load_sz(directory, tag, Path(tmp))
        if PEAKS.get(tag) != dim:
            raise ValueError("Inconsistent checkpoint tag and multiplet count")
        samples, logp, _ = draw(state, 512, seed=734)
        n = len(state.tensors)
        tables = [blocks(t, i, n) for i, t in enumerate(state.tensors)]
        params = encode(tables)
        np.savez(out / "amplitudes.npz", **params)
        rng = np.random.default_rng(735)
        starts = (rng.random((2048, 2, n)).argsort(axis=-1) < n // 2).reshape(-1, 2 * n)
        hops = samples.copy()
        for row in hops:
            sub = row.reshape(2, n)[rng.integers(2)]
            i = rng.choice(np.flatnonzero(sub))
            j = rng.choice(np.flatnonzero(1 - sub))
            sub[i], sub[j] = 0, 1
        assert ((hops != samples).sum(axis=1) == 2).all()
        x = np.concatenate((samples, hops, starts, boundaries(tables))).astype(np.int8)
        assert (x.reshape(-1, 2, n).sum(axis=-1) == n // 2).all()
        y = reference(tables, x)
        np.testing.assert_allclose(2 * y[: len(samples)].real, logp, atol=2e-11, rtol=0)
        finite = np.isfinite(y.real)
        assert finite[-5:].all()
        np.savez(out / "finite_check.npz", x=x[finite], logpsi=y[finite])
        np.savez(out / "support_check.npz", x=x, logpsi=y)
        print(
            json.dumps(
                {
                    "tag": tag,
                    "width": len(params["lane"]),
                    "lookup": params["lookup"].shape,
                    "coefficients": len(params["values"]),
                    "bytes": (out / "amplitudes.npz").stat().st_size,
                }
            )
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("tag", choices=PEAKS)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    main(args.directory, args.tag, args.out)
