"""Transfer A200 from P256 into a paired two-site continuation of P320."""

import csv
import json
import os
import sys
from pathlib import Path


def requests(source, table):
    if source["tag"] != "P320" or source["peak"] != 320:
        raise ValueError("wrong reference")
    ranks = source["ranks"]
    if [int(row["cut"]) for row in table] != list(range(1, 102)) or len(ranks) != 101:
        raise ValueError("cuts")
    a = [int(row["A200"]) for row in table]
    if not min(a) > 0 or max(a) != 235:
        raise ValueError("expected A200")
    limit = sum(k * k for k in ranks) * 97 // 100

    def caps(m):
        return [
            r if i < 2 or i >= 99 else max(1, m * x // 1000)
            for i, (r, x) in enumerate(zip(ranks, a, strict=True))
        ]

    m = 1000
    while sum(k * k for k in caps(m + 1)) <= limit:
        m += 1
    result = caps(m)
    if sum(k * k for k in result) > limit:
        raise ValueError("infeasible")
    return m, result


def plan(folder, stats, caps):
    with Path(caps).open() as f:
        table = list(csv.DictReader(f))
    source = json.loads(Path(stats).read_text())
    m, a = requests(source, table)
    print("SCALE", m / 1000, max(a), sum(k * k for k in a))
    with (folder / "transfer.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["cut", "P320", "U320", "G320"])
        for i, (r, k) in enumerate(zip(source["ranks"], a, strict=True), 1):
            w.writerow([i, r, 320, k])


def grow(folder, tag):
    from continue_run import filtered
    from train import b, d, from_tag, save

    with (folder / "transfer.csv").open() as f:
        bounds = [int(row[tag]) for row in csv.DictReader(f)]
    if len(bounds) != 101 or not 320 <= max(bounds) <= 400:
        raise ValueError("bad profile")
    op = filtered()
    state = from_tag("P320", dot=2)
    if state.center != 100:
        raise ValueError("expected right boundary")
    d.dmrg(
        op,
        state,
        n_sweeps=-1,
        bond_dims=[max(bounds)],
        noises=[0],
        thrds=[1e-10],
        decomp_type="PureSVD",
        iprint=1,
        store_wfn_spectra=False,
    )
    solver = d._dmrg
    solver.site_dependent_bond_dims = b.VectorVectorUBond([b.VectorUBond(bounds + [1])])
    solver.me.init_environments(False)
    e = solver.solve(1, False, 0.0, 0)
    print("SWEEP_MINIMUM", e, flush=True)
    save(state, tag)


if __name__ == "__main__":
    folder = Path(os.environ["MPSDIR"])
    if sys.argv[1] == "plan":
        plan(folder, *sys.argv[2:])
    elif sys.argv[1] in ("G320", "U320"):
        grow(folder, sys.argv[1])
    else:
        raise ValueError(sys.argv[1])
