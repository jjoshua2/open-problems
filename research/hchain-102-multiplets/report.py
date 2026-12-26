"""Recompute research gains from saved-state contractions, never from sweep minima."""

import csv
from pathlib import Path
import sys
import math

from forecast import model

here = Path(__file__).resolve().parent
logs = here / "logs"


def stored(file):
    data = {}
    for line in (logs / file).read_text().splitlines():
        if line.startswith("STORED "):
            _, tag, norm, total, per_atom = line.split()
            if tag in data or not abs(float(norm) - 1) < 2e-8:
                raise ValueError(line)
            total = float(total)
            if not math.isfinite(total) or abs(total / 102 - float(per_atom)) > 1e-13:
                raise ValueError(line)
            data[tag] = total
    return data


def report():
    with (here / "precursors.csv").open() as f:
        old = next(r for r in csv.DictReader(f) if r["pr"] == "395")
    ref, cut = (float(old[k]) for k in ("ref_total", "cut_total"))
    _, estimate = model(old)
    scale = 1e6 / 102
    run = stored("contractions.log")
    cross = stored("tighter.log")
    if not {"L80", "L121", "L132", "L160", "L200"} <= run.keys():
        raise ValueError("Incomplete budget ladder")
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "tag",
            "total_Ha",
            "Ha_per_atom",
            "gain_vs_old121",
            "gain_vs_old90",
            "forecast_gain",
            "observed_minus_forecast",
            "tighter_minus_tight",
        ]
    )
    for tag, e in run.items():
        gain = (ref - e) * scale
        predicted = (
            estimate(121) - estimate(int(tag[1:]))
            if tag in {"L132", "L160", "L200"}
            else None
        )
        delta = (cross[tag] - e) * scale if tag in cross else None
        out.writerow(
            [
                tag,
                e,
                e / 102,
                f"{gain:.6f}",
                f"{(cut - e) * scale:.6f}",
                "" if predicted is None else f"{predicted:.6f}",
                "" if predicted is None else f"{gain - predicted:.6f}",
                "" if delta is None else f"{delta:.9f}",
            ]
        )
    if not {"L121", "L160", "L200"} <= cross.keys():
        raise ValueError("Missing rechecks")
    if not all(abs((e - run[tag]) * scale) < 0.001 for tag, e in cross.items()):
        raise ValueError("Check operator sensitivity")


if __name__ == "__main__":
    report()
