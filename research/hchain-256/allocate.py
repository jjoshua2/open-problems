"""Single-pass compression with bond caps chosen entirely from P200."""

import csv
import json
import sys
from heapq import heappop, heappush
from pathlib import Path

import numpy as np
from cuts import survey
from overlap import inner, load

tags = ("F90", "A100", "A85")


def allocate(spectra, limit):
    # Additional mode k+1 at this bond costs (k+1)^2 - k^2 = 2*k + 1.
    # Use a prefix per bond. A last partially affordable step is skipped.
    caps = [1] * len(spectra)
    remaining = limit - len(spectra)
    heap = []

    def offer(i):
        k = caps[i]
        if k < len(spectra[i]):
            heappush(heap, (-spectra[i][k] / (2 * k + 1), i))

    for i in range(len(caps)):
        offer(i)
    while heap:
        _, i = heappop(heap)
        cost = 2 * caps[i] + 1
        if cost <= remaining:
            remaining -= cost
            caps[i] += 1
            offer(i)
    if sum(x * x for x in caps) > limit:
        raise ValueError("over budget")
    return caps


def plan(folder):
    spectra = []
    rows = list(survey(load(folder, "P200"), [], spectra))
    if len(rows) != 101 or max(row[1] for row in rows) != 200:
        raise ValueError("wrong source")
    flat = [min(90, len(block)) for block in spectra]
    cost = sum(x * x for x in flat)
    sched = [flat, allocate(spectra, cost), allocate(spectra, 85 * cost // 100)]
    if tags == ("A97",):
        sched = [allocate(spectra, 97 * cost // 100)]
    for name, caps in zip(tags, sched, strict=True):
        print(
            name,
            sum(x * x for x in caps),
            max(caps),
            sum(sum(s[d:]) for d, s in zip(caps, spectra, strict=True)),
        )
    with open("caps.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(("cut", *tags))
        for i, x in enumerate(zip(*sched, strict=True), 1):
            w.writerow((i, *x))


def truncate(folder):
    from train import d

    source = d.load_mps(tag="P200", nroots=1)
    if (source.center, source.dot) != (101, 1):
        raise ValueError("Expected P200 at right boundary")
    with open("caps.csv") as f:
        caps = list(csv.DictReader(f))
    if [int(r["cut"]) for r in caps] != list(range(1, 102)):
        raise ValueError("bad cuts")
    for tag in tags:
        state = d.copy_mps(source, tag=tag)
        state.info.load_mutable()
        for i in range(100, -1, -1):
            state.info.bond_dim = int(caps[i][tag])
            state.move_left(None, d.prule)
            if state.center != i:
                raise ValueError("center")
        state.info.bond_dim = max(int(r[tag]) for r in caps)
        state.save_data()
        state.info.save_data(str(folder / (tag + "-mps_info.bin")))
        print(
            tag,
            state.info.get_max_bond_dimension(),
            state.canonical_form[:4],
            flush=True,
        )


def measure(folder):
    from tight import load as operator
    from train import d, from_tag

    op = operator()
    for tag in tags:
        state = from_tag(tag, dot=1)
        z = d.expectation(state, d.get_identity_mpo(), state)
        if not 0.95 < z < 1.001:
            raise ValueError(z)
        e = d.expectation(state, op, state) / z
        if not np.isfinite(e):
            raise ValueError(e)
        print("STORED", tag, z, e, e / 102, flush=True)


def profile(folder, cap_table="caps.csv"):
    original = load(folder, "P200")
    refnorm = inner(original, original)
    with open(cap_table) as f:
        caps = list(csv.DictReader(f))
    records = {}
    actual = []
    for tag in tags:
        a = load(folder, tag)
        z = inner(a, a)
        fidelity = inner(original, a) ** 2 / (refnorm * z)
        if not 0.95 < fidelity < 1.0000000001:
            raise ValueError(fidelity)
        coeffs = sum(v.size for table in a for v in table.values())
        ranks = []
        for tbl in a[1:]:
            groups = {}
            for (charge, s, p, q), matrix in tbl.items():
                if s in [0, 1]:
                    groups[charge, s] = matrix.shape[0]
            ranks.append(sum(groups.values()))
        # block2 can keep extra sectors. Record the realized ranks after Sz expansion.
        actual.append(ranks)
        delta = [rank - int(row[tag]) for rank, row in zip(ranks, caps, strict=True)]
        size = sum((folder / f"F.MPS.{tag}.{i}").stat().st_size for i in range(102))
        records[tag] = dict(
            norm2=z,
            fidelity=fidelity,
            peak=max(ranks),
            max_extra=max(delta),
            min_extra=min(delta),
            sum_squares=sum(r * r for r in ranks),
            tensor_bytes=size,
            sz_coefficients=coeffs,
        )
        print(tag, records[tag], flush=True)
    with open("realized.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(("cut", *tags))
        for i, x in enumerate(zip(*actual, strict=True), 1):
            w.writerow((i, *x))
    Path("profiles.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    import os

    if sys.argv[2:] == ["--adjusted"]:
        tags = ("A97",)
    folder = Path(os.environ["MPSDIR"])
    {"plan": plan, "truncate": truncate, "measure": measure, "profile": profile}[
        sys.argv[1]
    ](folder)
