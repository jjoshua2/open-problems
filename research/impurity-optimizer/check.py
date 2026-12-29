"""Audit the archive with Python's standard library. Run without -O."""
import csv
import json
import math
from pathlib import Path
from statistics import median, mean

HERE = Path(__file__).resolve().parent
PIN = "4ec3ca28b0dee8b2ebb2116ff8f13e00b0ca1bba"
RUNTIME = "32ea0d68771d7bf4fc20a55cd2e5f28fedf9c8b85e1b6055578c05c439aec315"


def rows(name):
    with (HERE / name).open() as stream:
        return list(csv.DictReader(stream))


def read(name):
    return json.loads((HERE / name).read_text())


def ratio(sample, e, variance):
    n = sample["n_samples"]
    v = (n-1) * (sample["stderr_total"]**2 + sample["imag_stderr"]**2)
    return (v + (sample["mean_total"]-e)**2 + sample["imag_mean"]**2) / variance


def check():
    trials = rows("trials.csv")
    assert len(trials) == 15
    by_key = {}
    for r in trials:
        k = (int(r["instance"].split("_")[-1]), int(r["chi"]), r["layout"], r["graph"], r["sector"])
        assert k not in by_key
        by_key[k] = r
        assert abs(float(r["contracted"]) - float(r["second"])) < 1e-10
        assert abs(float(r["charge_deviation"])) < 1e-8
        assert abs(float(r["contracted"]) - float(r["target"]) - float(r["gap"])) < 1e-12
        assert int(r["sweeps_done"]) == int(r["sweeps"]) + 1
        assert int(r["seed"]) == 7290 and float(r["cpu_s"]) > 0
        if r["graph"] == "grouped":
            assert int(r["width"]) <= 26
    for n, chi in [(9, 64), (19, 64), (9, 192)]:
        stock, grouped = [by_key[n, chi, "arms", g, "even"] for g in ("stock", "grouped")]
        assert stock["sweeps_done"] == grouped["sweeps_done"]
        print(n, chi, "solver CPU ratio", float(stock["cpu_s"])/float(grouped["cpu_s"]))

    # Link archived weights and energies back to the unmodified entries and solver exports.
    baseline = "../impurity-soc-oracle/"
    expected = {}
    for key, seed in [("82", 7607), ("84", 7609), ("119", 7611)]:
        old = read(baseline + "cards/" + key + "-7291.json")
        expected[key] = (old["state_hash"], old["energy_total"], seed)
    for n, seed in [(9, 7601), (19, 7603)]:
        old, = [r for r in rows(baseline + "trials.csv") if r["instance"] == f"Impurity/TB-DMFT-SOC_{n}"
                and r["kind"] == "arms" and r["chi"] == "192"]
        expected["soc"+str(n)] = (old["sha256"], float(old["energy"]), seed)
    for key, n, chi, seed in [("new9", 9, 384, 7621), ("new19", 19, 192, 7623), ("large19", 19, 256, 7625)]:
        r = by_key[n, chi, "arms", "grouped", "even"]
        expected[key] = (r["exported"], float(r["contracted"]), seed)
    assert set(expected) == {p.name for p in (HERE / "checks").iterdir() if p.is_dir()}
    for key, (digest, e, seed) in expected.items():
        path = Path("checks", key)
        plan, entry, summary = [read(path / (f+".json")) for f in ("plan", "entry", "summary")]
        assert plan["seeds"] == [seed, seed+1]
        meta = plan["provenance"]
        assert meta["verifier_commit"] == PIN and meta["verifier_sha256"] == RUNTIME
        assert meta["impurity_mps"] == "endpoint-v1" and len(meta["hamiltonian_sha256"]) == 64
        assert meta["checkpoint_sha256"] == digest and entry["research"] == meta
        assert summary["passed"] and not summary["problems"] and summary["mode"] == "research"
        assert entry["verified"] and not entry["second_sampler"] and entry["evidence"] == "research only"
        assert abs(entry["energy_total"] - e) < 1.e-10 and entry["energy_total"] == summary["energy_per_site"]
        ratios = []
        for j, f in enumerate(("first", "second")):
            card = read(path / (f+".json"))
            s = card["sampling"]
            assert card["full_budget"] and card["qualified"] and card["status"] == "pass"
            assert card["state_hash"] == digest and card["research"] == meta
            assert card["energy_total"] == entry["energy_total"]
            assert card["instance_id"] == plan["instance_id"] == entry["instance_id"]
            assert s["seed"] == card["seed"] == seed+j and s["n_samples"] == card["n_samples"] == 512
            assert math.isclose((s["mean_total"]-card["energy_total"])/s["stderr_total"],s["z"],abs_tol=1e-12)
            assert abs(s["z"]) <= 4 and abs(s["imag_mean"]) <= max(1e-10*abs(e), 4*s["imag_stderr"])
            assert all(g["status"] == "pass" for g in card["gates"])
            assert {"format","size","real","sector","stated energy","sampling"} <= {g["name"] for g in card["gates"]}
            if key.isdigit():
                assert meta["variance"] == "no" and card["variance_total"] is None
            else:
                assert meta["variance"] == "auto" and card["variance_total"] > 0
                ratios.append(ratio(s,card["energy_total"],card["variance_total"]))
        print(key, entry["energy_total"], "sampled / contracted residual squared", ratios or "disabled")

    base = read("checks/new19/first.json")
    batches = [json.loads(s) for s in (HERE / "residual.jsonl").read_text().splitlines()]
    assert [b["sampling"]["seed"] for b in batches] == list(range(7701,7717))
    for b in batches:
        assert b["state"] == base["state_hash"] and b["sampling"]["n_samples"] == 512
        assert b["residual_squared"] == base["variance_total"]
        assert math.isclose(ratio(b["sampling"], base["energy_total"], base["variance_total"]), b["ratio"])
    a = [b["ratio"] for b in batches]
    print("16 batches, median, pooled, largest share", median(a), mean(a), max(a)/sum(a))


if __name__ == "__main__":
    check()
