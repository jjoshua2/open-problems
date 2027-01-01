"""Independent cross-receipt audit (not a new numerical proof)."""
import csv
import json
import sys
from pathlib import Path
from fractions import Fraction

def main(run, geometry_result, original_registry):
    run = Path(run)
    load = lambda name: json.loads((run / name).read_text())
    stream = lambda name: [json.loads(l) for l in (run / name).read_text().splitlines()]
    r, e = load("RESULT.json"), load("EXIT.json")
    lines = stream("DIGESTS.jsonl")
    assert len(lines) == len({l["key"] for l in lines}) == r["digest_events"] == 1040
    d = load("FINAL-DIGESTS.json")
    assert {l["key"]: l["value"] for l in lines} == d
    assert {int(k.split("/")[1]) for k in d if k.startswith("regen/")} == set(range(28))
    p = stream("PHASES.jsonl")
    assert p == load("FINAL-PHASES.json") and len(p) == r["phase_events"] == 1264
    assert max(i["expected_bound_bytes"] for i in p) == r["max_predicted_bytes"] < 13 * 2**29
    assert max(i["other_bytes"] for i in p) == r["max_observed_overhead_bytes"] < 2**30
    assert max(i["vm_size_bytes"] for i in p) == r["max_phase_vm_bytes"] < 13 * 2**29
    m = stream("monitor.jsonl")
    # The public trace is periodically logged, not every internal monitor sample.
    assert e["samples"] >= len(m) > 500
    for k, a in [("rss_kib","peak_rss_kib"), ("vmsize_kib","peak_vmsize_kib"),
                 ("cpu_ticks","peak_cpu_ticks"), ("threads","peak_threads")]:
        assert max(i[k] for i in m) <= e[a]
    for k,a in [("available_kib","min_available_kib"), ("free_disk_bytes","min_free_disk_bytes")]:
        assert min(i[k] for i in m) >= e[a]
    assert e["reason"] == "EXIT" and e["returncode"] == 0 and e["witness_unchanged"]
    assert e["witness_sha_after"] == r["final_witness_sha"] == "2e595dd71dccd91f835eddb53229a9a2881c0a609d5c21f382dc23bf8e4598aa"
    assert e["peak_rss_kib"] < e["rss_cap_kib"] and e["peak_vmsize_kib"] < e["vm_cap_kib"]
    assert e["min_free_disk_bytes"] >= e["disk_floor_bytes"] and e["min_available_kib"] >= e["mem_floor_kib"]
    assert r["numeric_gate_pass"] and r["raw_matched_within_1micro"] and r["directed_at_least_author"]
    directed, raw = Fraction(r["directed_exact"]), Fraction(r["raw_exact"])
    assert directed == Fraction(-1419921,2500000) == Fraction(raw*10**7//1,10**7)
    assert abs(raw-Fraction("-0.5679683393195255")) < Fraction(1,10**6)
    g = json.loads(Path(geometry_result).read_text())
    assert len(g) == r["geometry_pass_count"] == 14 and set(g) == set(r["candidate_rows"])
    with open(original_registry, newline="", encoding="utf-8") as f:
        best = {z["instance"]: z for z in csv.DictReader(f)}
    for k,z in sorted(g.items()):
        n = int(k.split("_")[1])
        assert z["geometry"] == "PASS" and Fraction(z["historical_floor"]) == directed
        assert z["parent"]["D6"] == 12 and z["parent"]["entropy_sites"] == 35 and z["parent"]["ordered_orbit_equal"]
        assert z["parent"]["bonds"] == 3*z["parent"]["N"]
        assert Fraction(r["candidate_rows"][k]) == 4*n*directed == Fraction(best[k]["storage_total_lower_exact"])
        assert Fraction(best[k]["physical_lower_exact"]) == directed
        print(k, Fraction(r["candidate_rows"][k]))
    print(f"PASS: {len(d)} digests, 28 regen, {len(p)} phases, {len(m)} logged monitor samples within {e['samples']} total sample extrema, {len(g)} same registry rows.")
    print("Raw difference:", float(raw-Fraction("-0.5679683393195255")))

if __name__=="__main__":
    main(*sys.argv[1:])
