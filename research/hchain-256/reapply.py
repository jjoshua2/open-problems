"""Restore the local caps after the one-site sweep and measure both arms again."""

import csv
import os
import sys
from pathlib import Path

import allocate

root = Path(__file__).resolve().parent
folder = Path(os.environ["MPSDIR"])
allocate.tags = ("RF90", "RA97")


def retruncate():
    from train import d

    for tag in allocate.tags:
        src = d.load_mps(tag="P" + tag[1:], nroots=1)
        if (src.center, src.dot) != (101, 1):
            raise ValueError("expected one-site state at right")
        with (root / ("caps97.csv" if tag == "RA97" else "caps.csv")).open() as f:
            ranks = [int(row[tag[1:]]) for row in csv.DictReader(f)]
        # These archives have the final leg fused left. Reorient it before moving.
        state = d.copy_mps(src, tag=tag)
        if state.canonical_form[-1] == "K":
            state.flip_fused_form(101, None, d.prule)
            state.save_data()
        state.info.load_mutable()
        for dim in reversed(ranks):
            state.info.bond_dim = dim
            state.move_left(None, d.prule)
        if state.center != 0:
            raise ValueError(tag)
        state.info.bond_dim = max(ranks)
        state.save_data()
        state.info.save_data(str(folder / (tag + "-mps_info.bin")))
        print(tag, state.canonical_form[:4], flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "truncate":
        retruncate()
    elif sys.argv[1] == "measure":
        allocate.measure(folder)
    elif sys.argv[1] == "profile":
        with (
            (root / "caps.csv").open() as a,
            (root / "caps97.csv").open() as b,
            Path("compare.csv").open("w") as out,
        ):
            w = csv.writer(out, lineterminator="\n")
            w.writerow(["cut", *allocate.tags])
            for i, j in zip(csv.DictReader(a), csv.DictReader(b), strict=True):
                w.writerow([i["cut"], i["F90"], j["A97"]])
        allocate.profile(folder, "compare.csv")
    else:
        raise ValueError(sys.argv[1])
