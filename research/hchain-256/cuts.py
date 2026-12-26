"""Find the singlet Schmidt spectrum and necessary fidelity loss at each cut."""

import argparse
import csv
from pathlib import Path

import numpy as np
from overlap import load
from spin_check import add


def suffixes(tensors):
    env = [None] * len(tensors) + [{(102, 0): np.ones((1, 1))}]
    for i in reversed(range(len(tensors))):
        e = {}
        for (N, z, p, q), a in tensors[i].items():
            r = env[i + 1].get((N + p, z + q))
            if r is not None:
                add(e, (N, z), a @ r @ a.T)
        env[i] = e
    return env


def extract(left, right):
    """The z block contains one copy of each spin s >= z with the same parity."""
    blocks = {}
    for (N, z), a in left.items():
        if z < 0 or (N, z) not in right:
            continue
        b = right[N, z]
        d, u = np.linalg.eigh((a + a.T) / 2)
        if d.min() < -1e-10:
            raise ValueError("negative prefix Gram")
        basis = u * np.sqrt(d.clip(0.0))
        v = basis.T @ b @ basis
        vals = np.linalg.eigvalsh((v + v.T) / 2)
        if vals.min() < -1e-10:
            raise ValueError("negative weight")
        blocks[N, z] = vals.clip(0.0)
    spectrum = []
    max_error = 0.0
    for (N, z), arr in blocks.items():
        # Take the multiset difference by removing a nearest copy of each
        # eigenvalue present at z+2 in the same charge sector.
        remain = list(arr)
        for weight in reversed(blocks.get((N, z + 2), [])):
            if not remain:
                raise ValueError("bad spin dimensions")
            k = min(range(len(remain)), key=lambda i: abs(remain[i] - weight))
            max_error = max(max_error, abs(remain.pop(k) - weight))
        spectrum.extend(((z + 1) * w, N, z) for w in remain)
    spectrum.sort(reverse=True)
    if abs(sum(w for w, _, _ in spectrum) - 1) > 1e-10 or max_error > 1e-10:
        raise ValueError(("spin multiplicity", max_error))
    return spectrum, max_error


def survey(tensors, targets, spectra=None):
    env = suffixes(tensors)
    left = {(0, 0): np.ones((1, 1))}
    if abs(float(env[0][0, 0].item()) - 1) > 1e-10:
        raise ValueError("norm")
    for cut, tensor in enumerate(tensors[:-1], 1):
        step = {}
        for (N, z, p, q), a in tensor.items():
            if (N, z) in left:
                add(step, (N + p, z + q), a.T @ left[N, z] @ a)
        left = step
        data, error = extract(left, env[cut])
        if spectra is not None:
            spectra.append([float(w) for w, _, _ in data])
        yield [
            cut,
            len(data),
            error,
            *[sum(w for w, _, _ in data[d:]) for d in targets],
        ]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("directory", type=Path)
    ap.add_argument("tag", choices=["L200", "P200", "P256"])
    args = ap.parse_args()
    targets = [80, 90, 121, 132, 160, 200]
    rows = list(survey(load(args.directory, args.tag), targets))
    if max(row[1] for row in rows) != int(args.tag[1:]):
        raise ValueError("rank mismatch")
    with open(args.tag + "-cuts.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["cut", "rank", "spin_error", *[f"D{d}" for d in targets]])
        w.writerows(rows)
    print("max spin discrepancy", max(row[2] for row in rows))
    for j, d in enumerate(targets, 3):
        lost = np.array([x[j] for x in rows])
        print(
            d,
            "peak",
            lost.max(),
            "location",
            lost.argmax() + 1,
            "sum",
            lost.sum(),
            "edge 20",
            lost[:10].sum() + lost[-10:].sum(),
        )
