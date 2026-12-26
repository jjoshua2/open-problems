"""Paired single-pass tests with the high-budget H102 states."""

import csv
import json
import os
import sys
from pathlib import Path

import numpy as np
from allocate import allocate
from cuts import survey
from overlap import inner, load

folder = Path(os.environ["MPSDIR"])
source = sys.argv[2]
budget = int(sys.argv[3])
flat, adaptive = "F" + str(budget), "A" + str(budget)
tags = (flat, adaptive)


def plan():
    spectra = []
    rows = list(survey(load(folder, source), [budget], spectra))
    if len(rows) != 101 or max(r[1] for r in rows) != int(source[1:]):
        raise ValueError("source")
    f = [min(budget, len(s)) for s in spectra]
    limit = sum(i * i for i in f)
    if budget == 320:
        if source != "P320":
            raise ValueError("use P320 for the hard-ceiling screen")
        limit = 90 * limit // 100
        common = max(
            k
            for k in range(1, 321)
            if sum(min(k, len(s)) ** 2 for s in spectra) <= limit
        )
        f = [min(common, len(s)) for s in spectra]
        a = allocate(spectra, limit)
    else:
        a = allocate(spectra, 97 * limit // 100)
    with (folder / "caps.csv").open("w", newline="") as fp:
        w = csv.writer(fp, lineterminator="\n")
        w.writerow(
            [
                "cut",
                "source_rank",
                "spin_error",
                flat,
                adaptive,
                "flat_loss",
                "adaptive_loss",
            ]
        )
        for (i, d, e, t), x, y, s in zip(rows, f, a, spectra, strict=True):
            w.writerow([i, d, e, x, y, sum(s[x:]), sum(s[y:])])
    for name, caps in zip(tags, [f, a], strict=True):
        print(
            "PLAN",
            name,
            min(caps),
            max(caps),
            sum(c * c for c in caps),
            sum(sum(s[d:]) for d, s in zip(caps, spectra, strict=True)),
            flush=True,
        )


def levels(tag):
    with (
        folder / ("sector_caps.csv" if tag.startswith("C") else "caps.csv")
    ).open() as fp:
        rows = list(csv.DictReader(fp))
    if [int(r["cut"]) for r in rows] != list(range(1, 102)):
        raise ValueError("cuts")
    return [int(r[tag]) for r in rows]


def compress(selected):
    from train import d

    original = d.load_mps(tag=source, nroots=1)
    if original.dot != 1 or original.center not in (0, 101):
        raise ValueError("center")
    for tag in selected:
        state = d.copy_mps(original, tag=tag)
        if state.center == 0:
            d.align_mps_center(state, 101)
        if state.canonical_form[-1] == "K":
            state.flip_fused_form(101, None, d.prule)
            state.save_data()
        state.info.load_mutable()
        bounds = levels(tag)
        for k in reversed(bounds):
            state.info.bond_dim = k
            state.move_left(None, d.prule)
        if state.center != 0:
            raise ValueError(tag)
        state.info.bond_dim = max(bounds)
        state.save_data()
        state.info.save_data(str(folder / (tag + "-mps_info.bin")))
        print("COMPRESSED", tag, state.center, flush=True)


def profile(selected):
    original = load(folder, source)
    z0 = inner(original, original)
    for tag in selected:
        a = original if tag == source else load(folder, tag)
        z = inner(a, a)
        fidelity = inner(original, a) ** 2 / (z * z0)
        if not 0.95 < fidelity < 1.0000000001 or not 0.95 < z < 1.001:
            raise ValueError((z, fidelity))
        ranks = []
        for tbl in a[1:]:
            groups = {}
            for (charge, s, p, q), matrix in tbl.items():
                if s in (0, 1) and (
                    groups.setdefault((charge, s), matrix.shape[0]) != matrix.shape[0]
                ):
                    raise ValueError(tag)
            ranks.append(sum(groups.values()))
        if len(ranks) != 101:
            raise ValueError(tag)
        stats = {
            "tag": tag,
            "norm2": z,
            "fidelity": fidelity,
            "peak": max(ranks),
            "sum_squares": sum(i * i for i in ranks),
            "tensor_bytes": sum(
                (folder / f"F.MPS.{tag}.{i}").stat().st_size for i in range(102)
            ),
            "sz_coefficients": sum(v.size for tbl in a for v in tbl.values()),
        }
        print("STATS", stats, flush=True)
        (folder / (tag + ".json")).write_text(
            json.dumps(dict(**stats, ranks=ranks), indent=2) + "\n"
        )
        del a


def measure(selected):
    from tight import load as operator
    from train import d, from_tag

    op = operator()
    if abs(op.const_e - 429.12240778933455) > 1e-9:
        raise ValueError("wrong Hamiltonian")
    for tag in selected:
        state = from_tag(tag, dot=1)
        z = d.expectation(state, d.get_identity_mpo(), state)
        if not 0.95 < z < 1.001:
            raise ValueError(z)
        total = d.expectation(state, op, state) / z
        if not np.isfinite(total):
            raise ValueError(total)
        print("STORED", tag, z, total, total / 102, flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "plan":
        plan()
    elif sys.argv[1] == "compress":
        compress(sys.argv[4:] or tags)
    elif sys.argv[1] == "profile":
        profile(sys.argv[4:] or (source, *tags))
    elif sys.argv[1] == "measure":
        measure(sys.argv[4:] or tags)
    else:
        raise ValueError(sys.argv[1])
