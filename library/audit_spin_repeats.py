"""Summarize the preselected December 26 spin replays. No new scorecards."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np

import recheck
import spin_sensitivity as spin

RELEASE = "93bfcc4760c29f6d48468a032815febfd22f6ccd"


def concentration(energies):
    """Share of centered sum of squares and maximal single-observation influence."""
    x = np.asarray(energies, dtype=float)
    if x.ndim != 2 or x.size < 2 or not np.isfinite(x).all():
        raise ValueError("Expected a finite series of local energies")
    d = x - x.mean()
    maximum = float(np.abs(d).max())
    total = float(np.sum(d*d))
    return dict(largest_squared_share=maximum**2/total if total else None,
                max_leave_one_draw_change=maximum/(x.size - 1))


def check_run(directory, row, archived):
    """Check both seeds, retained arrays and the operator comparisons for one repeat."""
    n = int(row["pr"])
    result = json.loads((directory / "diagnostic.json").read_text())
    nc = int(archived["chains"])
    long = 512
    short = 64
    seed = 82400000 + n
    common = dict(pr=n, chains=nc, first_seed=seed, second_seed=seed + 1, sampler=spin.REV,
                  instance=row["instance_sha256"], state=row["state_sha256"],
                  checkpoint=row["weights_sha256"], diagnostic_only=True)
    if n == 344:
        common.update(sum_revision=spin.SUM_REV)
    for sub, burn, keep, compare in (("", 4096, long, "local_energy_check"),
                                    ("short", 16, short, "short_local_energy_check")):
        plan = json.loads((directory / sub / "plan.json").read_text())
        if not all(plan[k] == v for k, v in dict(common, sweeps=burn, keep=keep).items()):
            raise ValueError(f"Incorrect spin plan on #{n}")
        if sub == "" and any(result[k] != v for k, v in plan.items()):
            raise ValueError(f"Result disagrees with plan on #{n}")
        for key in ("library_sha256", "sum_sha256"):
            if result.get(key) != plan.get(key):
                raise ValueError(f"Mixed sampler builds on #{n}")
        check = result[compare]
        if check["n"] != 2 * nc or check["verifier"] != RELEASE or not math.isfinite(check["max_abs_total"]):
            raise ValueError(f"Wrong endpoint comparison on #{n}")
    contrast = spin.contrast(directory / "short", directory)
    if contrast != result["warmup_contrast"]:
        raise ValueError(f"Paired estimates disagree on #{n}")
    parts = []
    for block in (0, 1):
        with np.load(directory / f"b{block}.npz", allow_pickle=False) as z:
            parts.append(z["eloc"] / (4 * z["x"].shape[-1]))
    series = np.concatenate(parts)
    if series.shape != (nc, long):
        raise ValueError(f"Wrong spin series dimensions on #{n}")
    for field, value in spin.error_estimates(series).items():
        if field == "se_by_block_size":
            for width, estimate in value.items():
                np.testing.assert_allclose(estimate, result[field][width], rtol=1e-10, atol=1e-14)
        else:
            np.testing.assert_allclose(value, result[field], rtol=1e-10, atol=1e-14)
    return dict(pr=n, instance=row["instance"], seed=seed, chains=nc, draws=long,
                archived_short_minus_long=float(archived["short_minus_long"]),
                draw_window=short, short_minus_long=contrast["short_minus_long"],
                paired_se=contrast["paired_se"], max_initial_short=max(contrast["short_initial_run"]),
                max_initial_long=max(contrast["long_initial_run"]), long_energy=result["energy_per_site"],
                long_chain_se=result["se_between_chains"], sensitivity_scale=result["sensitivity_scale"],
                **concentration(series), submitted=row["submitted"], submitted_sigma=row["sigma"],
                max_abs_total_error=max(result[key]["max_abs_total"]
                                        for key in ("local_energy_check", "short_local_energy_check")),
                checkpoint_sha256=row["weights_sha256"])


def report(root):
    with (recheck.TABLE.parent / "warmup_contrast.csv").open(newline="") as f:
        first = {r["pr"]: r for r in csv.DictReader(f) if r["experiment"] == "first"}
    with recheck.TABLE.open(newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["category"] == "spin-short-burn"]
    if set(first) != {r["pr"] for r in rows}:
        raise ValueError("Check spin inventory")
    for row in rows:
        folder = root / row["pr"]
        if (folder / "diagnostic.json").exists():
            yield check_run(folder, row, first[row["pr"]])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path, help="Folder containing one numbered directory per repeat")
    results = list(report(p.parse_args().root))
    if not results:
        p.error("No completed spin repeats")
    writer = csv.DictWriter(sys.stdout, fieldnames=results[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
