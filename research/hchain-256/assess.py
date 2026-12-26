"""Check the allocation report and show losses relative to the common source."""

import csv
import json
from pathlib import Path

root = Path(__file__).resolve().parent
with (root.with_name("hchain-102-multiplets") / "results.csv").open() as f:
    source = float(next(x for x in csv.DictReader(f) if x["tag"] == "P200")["total_Ha"])
with (root / "P200-cuts.csv").open() as f:
    tails = [float(x["D90"]) for x in csv.DictReader(f)]
if len(tails) != 101:
    raise ValueError(len(tails))
print(
    "D90 peak cut",
    1 + tails.index(max(tails)),
    "fraction at outer 10+10",
    sum(tails[:10] + tails[-10:]) / sum(tails),
)
for suffix in ["", "97"]:
    profiles = json.loads((root / ("profiles" + suffix + ".json")).read_text())
    with (root / ("realized" + suffix + ".csv")).open() as f:
        ranks = list(csv.DictReader(f))
    with (root / ("caps" + suffix + ".csv")).open() as f:
        caps = list(csv.DictReader(f))
    rows = (root / ("compressed" + suffix + ".log")).read_text().splitlines()
    for tag, info in profiles.items():
        real = [int(row[tag]) for row in ranks]
        req = [int(row[tag]) for row in caps]
        diff = [a - b for a, b in zip(real, req, strict=True)]
        if (
            len(diff) != 101
            or max(real) != info["peak"]
            or sum(x * x for x in real) != info["sum_squares"]
        ):
            raise ValueError(tag)
        if (max(diff), min(diff)) != (info["max_extra"], info["min_extra"]):
            raise ValueError(tag)
        [(_, _, z, e, per)] = [
            row.split() for row in rows if row.startswith("STORED " + tag + " ")
        ]
        if (
            not abs(float(z) - info["norm2"]) < 1e-10
            or not abs(float(e) / 102 - float(per)) < 1e-12
        ):
            raise ValueError(tag)
        print(
            tag,
            "infidelity",
            1 - info["fidelity"],
            "loss",
            round((float(e) - source) * 1e6 / 102, 6),
            "coefficients",
            info["sz_coefficients"],
        )
