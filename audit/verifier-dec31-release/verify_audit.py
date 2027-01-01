"""Offline cross-check of the December 31 inventory, probe coverage and archived diagnostics."""
import csv
import json
import math
from pathlib import Path
from statistics import mean, stdev

HERE = Path(__file__).resolve().parent


def read(filename):
    with (HERE / filename).open(newline="") as f:
        return list(csv.DictReader(f))


def keyed(data):
    by_key = {(int(r["pr"]), r["instance"]): r for r in data}
    assert len(by_key) == len(data)
    return by_key


archive = keyed(read("inventory.csv"))
probes = keyed(read("translations.csv"))
assert len(archive) == 501 and len(probes) == 259
assert probes.keys() == {k for k, r in archive.items() if r["review"] == "translation probe"}
worst = 0.
for key, row in probes.items():
    assert row["parameters_sha256"] == archive[key]["checkpoint_sha256"]
    assert int(row["seed"]) == 20261231 + key[0]
    for spin in ("max_up", "max_down"):
        err = float(row[spin])
        assert 0 <= err <= 1e-6 and row["verdict"] == "pass"
        worst = max(worst, err)
official = [k for k in probes if archive[k]["official_record"] == "yes"]
assert len(official) == 14
print("Translation probes", len(probes), "including", len(official), "record marks. Worst", worst)
plan = keyed(read("recheck-plan.csv"))
assert len(plan) == 43 and sum(v["action"] == "recheck" for v in plan.values()) == 23
for row in read("historical_flags.csv"):
    k = int(row["pr"]), row["instance"]
    assert k in plan and row["checkpoint_sha256"] == archive[k]["checkpoint_sha256"]
influence = []
for r in read("../followup/spin_repeats.csv"):
    k = int(r["pr"]), r["instance"]
    assert r["checkpoint_sha256"] == archive[k]["checkpoint_sha256"]
    f = float(r["largest_squared_share"])
    n = int(r["chains"]) * int(r["draws"])
    if f >= .05 and 4/f - 3 < math.isqrt(n) + 1:
        influence.append(k[0])
assert len(influence) == 13
print("Independent spin diagnostic warnings", sorted(influence))
windows = []
for sweeps in (16, 4096):
    rows = read(f"../followup/344-window-{sweeps}.csv")
    assert [(int(r["chain"]), int(r["draw"])) for r in rows] == [(i, j) for i in range(16) for j in range(64)]
    windows.append([mean(float(r["replay_total"])/512 for r in rows if int(r["chain"]) == i) for i in range(16)])
d = [a - b for a, b in zip(*windows)]
loo = [mean(d[:i] + d[i+1:]) for i in range(len(d))]
print("344 early minus late", mean(d), "SE", stdev(d)/4, "range omitting one chain", min(loo), max(loo))
root = HERE / "mps-229" / "retry"
entry = json.loads((root / "entry.json").read_text())
assert entry["verified"] and not entry["problems"]
for tag in ("first", "second"):
    c = json.loads((root / (tag + ".json")).read_text())
    assert c["state_hash"] == archive[229, c["instance_id"]]["checkpoint_sha256"]
    assert c["sampling"]["n_samples"] == 512
    assert abs(c["log_norm"] - c["sampling"]["qr_log_norm_squared"]) <= 1e-8
    assert c["status"] == "pass" and c["qualified"] and c["energy_per_site"] == entry["energy_per_site"]
print("229 energy per site", entry["energy_per_site"])
