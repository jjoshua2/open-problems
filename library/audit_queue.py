"""Build the December 26 checklist from the pinned index artifacts. No scoring or downloads."""
import csv
import json
import math
import sys

import recheck
from replay_lattice import ARCHIVED, PROPOSAL, RESULT_BLOB, reference

HERE = recheck.Q04.parent
# Instance JSON fingerprint in the scorer includes the reference rows.
# These values are for the three paired experiments in this follow-up only.
INSTANCES = {
    "39": "8e5f9fc01eaec4b0760b7f0742b928f085d646b45e29ef5d66a8b9035125d472",
    "64": "7dc43e319b4b41ab5d8bd755e66d0c4bbece9cd4a1d52fd90e57ca33acb5cc66",
    "85": "713b88d1ce27b649a7360b66a9d7c6159be11a41f8f5207bb1118f223adff8ee",
}
CURRENT = recheck.PAIR_REVISION
RELEASES = {
    "71ff5a2be62c46ebd2417a82a247acbdadc0601e": "13434c3e47a47ce415d9933d37781e3e5d14bba1034919fb7c2db4df95ef5e39",
    CURRENT: "5b4c9567948585cd50097d771b58386a4c2242844010d910bfd62d0afa63c72a",
}


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_attempt(row, run):
    """Check consistency of the saved run. Only the verifier makes a pair decision."""
    n = row["pr"]
    plan = run["plan.json"]
    info = plan["provenance"]
    seeds = plan["seeds"]
    require(plan["mode"] == "research" and plan["instance_id"] == row["instance"]
            and info["checkpoint_sha256"] == row["weights_sha256"]
            and info["state_file_sha256"] == row["state_sha256"]
            and info["instance_sha256"] == INSTANCES[n]
            and info["verifier_sha256"] == RELEASES[info["verifier_commit"]]
            and len(set(seeds)) == len(seeds) == 2, f"Wrong run for #{n}")
    summary = run.get("summary.json", {})
    passed = run.get("exit_code") == 0 and summary.get("passed") is True
    outcome = "passed" if passed else "failed" if "exit_code" in run else "incomplete"
    require(run["status"] == outcome, f"Inconsistent outcome for #{n}")
    cards = []
    for i, variant in enumerate(("first", "second")):
        card = run.get(variant + ".json")
        if card is None:
            continue
        require(card["seed"] == seeds[i] and card["variant"] == variant
                and card["instance_id"] == row["instance"] and card["research"] == info,
                f"Wrong {variant} card for #{n}")
        cards.append(card)
    if not passed:
        return outcome
    entry = run["entry.json"]
    require(len(cards) == 2 and cards[0]["state_hash"] == cards[1]["state_hash"]
            and entry["instance_id"] == row["instance"] and entry["research"] == info
            and entry["evidence"] == "research only" and summary["mode"] == "research"
            and entry["variants"] == ["first", "second"] and entry["second_sampler"] is True
            and len(entry["measurements"]) == 2
            and entry["verified"] is True and not entry["problems"] and not summary["problems"],
            f"Missing or inconsistent combination for #{n}")
    heg = row["instance"].startswith("HEG2D/")
    for i, (card, recorded) in enumerate(zip(cards, entry["measurements"])):
        fields = ("seed", "energy_per_site", "sigma_per_site", "status", "qualified", "n_samples",
                  "wall_s", "state_hash", "variant", "verifier")
        require(all(card[key] == recorded[key] for key in fields),
                f"Combined measurement disagrees with scorecard for #{n}")
        require(card["full_budget"] is True and card["qualified"] is True
                and card["evidence"] == "research" and card["status"] in ("pass", "warn")
                and card["n_samples"] >= card["budget_samples"] == (65536 if heg else 131072)
                and card["n_chains"] * card["n_steps"] == card["n_samples"]
                and card["n_chains"] == (128 if heg else (64, 128)[i])
                and card["n_burn"] >= ((2000, 42000)[i] if heg else 256)
                and math.isfinite(card["energy_per_site"]) and 0 < card["sigma_per_site"] < math.inf
                and not any(k in card for k in ("evaluator", "kernel_check", "compression_kernel")),
                f"Unexpected evidence on #{n}")
    ea, eb = (c["energy_per_site"] for c in cards)
    sa, sb = (c["sigma_per_site"] for c in cards)
    scale = min(sa, sb)
    wa, wb = (scale / sa) ** 2, (scale / sb) ** 2
    expected = dict(energy_per_site=(wa * ea + wb * eb) / (wa + wb),
                    sigma_per_site=scale / math.sqrt(wa + wb),
                    agreement_sigmas=abs(ea - eb) / math.hypot(sa, sb))
    for k, value in expected.items():
        require(summary[k] == entry[k] and math.isclose(summary[k], value, rel_tol=1e-13),
                f"Bad combination for #{n}")
    require(expected["agreement_sigmas"] <= 2.5, f"Excessive disagreement for #{n}")
    warnings, unreliable = [], []
    for card in cards:
        gates = card["gates"] + card.get("physics_gates", [])
        require(gates and all((g.get("status") in ("pass", "warn") or
                               ("status" not in g and g.get("pass") is True))
                              and g.get("pass") is not False for g in gates),
                f"Missing or failed gate for #{n}")
        warnings.append([g["name"] for g in gates if g.get("status") == "warn"])
        alpha = (card.get("values") or {}).get("alpha")
        if ((isinstance(alpha, (int, float)) and math.isfinite(alpha) and alpha < 2)
                or any(g["name"] == "tails" and "sigma unreliable" in g.get("detail", "")
                       for g in card["gates"])):
            unreliable.append(card["seed"])
    require(summary["warnings"] == warnings and summary["unreliable_sigma_seeds"] == unreliable,
            f"Missing or incorrect warnings for #{n}")
    return outcome


def research_result(row, files):
    """Expose a single 2.2 attempt with the original seeds even after a technical failure."""
    n = row["pr"]
    base = f'python "$INDEX/library/recheck.py" {n}' + (" --q04" if row.get("superseded") else "")
    output = f' --dir runs/{n}-{row["weights_sha256"][:8]}'
    standard = []
    attempts = []
    for p in files:
        run = json.loads(p.read_text())
        outcome = check_attempt(row, run)
        attempts.append(outcome)
        plan = run["plan.json"]
        if plan["provenance"]["verifier_commit"] == CURRENT:
            standard.append((p.name, plan, run["summary.json"] if outcome == "passed" else None))
    require(len(standard) <= 1, f"Keep multiple 2.2 attempts separate on #{n}")
    require(attempts.count("passed") == int(bool(standard and standard[0][2])),
            f"Unexpected earlier passing pair for #{n}")
    flags = replay = name = ""
    result = {}
    if standard:
        name, plan, result = standard[0]
        inputs = plan["inputs"]
        chunk, hours = int(inputs[inputs.index("--chunk-size")+1]), float(plan["max_hours"])
        a, b = plan["seeds"]
        require(chunk > 0 and 0 < hours < math.inf and
                all(type(x) is int and 0 <= x < 2**32 for x in (a, b)), f"Invalid settings for #{n}")
        flags = f" --chunk-size {chunk} --max-hours {hours:g}"
        require(recheck.replay_settings(row) == ([a, b], chunk, hours), f"Wrong replay settings on #{n}")
        replay = base + " --replay-pair" + flags + f" --seeds {a} {b}" + output + "-replay"
        result = result or {}
    return dict(pair_attempts="|".join(p.name for p in files), outcomes="|".join(attempts),
                research_pair_passed=bool(result), research_pair_file=name,
                research_energy=result.get("energy_per_site", ""), research_sigma=result.get("sigma_per_site", ""),
                research_warnings="|".join(f"{variant}/{gate}" for variant, warnings in
                                           zip(("first", "second"), result.get("warnings", []))
                                           for gate in warnings),
                unreliable_sigma_seeds="|".join(map(str, result.get("unreliable_sigma_seeds", []))),
                replay_research_pair=replay, reproduce=base + flags + output)


def retained_matches(replays, kernel, tuning):
    """Separate the ability to reproduce archived estimates from research pair verdicts."""
    data = [r for r in replays if r["kernel"] == kernel]
    if not data:
        return ""
    expected = {r["seed"]: r for r in tuning}
    require(len(data) == len(expected) == 2 and {r["seed"] for r in data} == expected.keys(),
            "Unexpected production seeds")
    matches = 0
    for r in data:
        t = expected[r["seed"]]
        step = t["old_match" if kernel == "old" else "corrected_match"]
        require(t["scorecard"] == r["scorecard"] and step == r["step_matches"],
                "Inconsistent warm-up and production replay")
        card = json.loads((recheck.ROOT / t["scorecard"]).read_text())
        fields = {"energy": "energy_per_site", "sigma": "sigma_per_site", "variance_total": "variance_total"}
        require(int(r["retained"]) == card["n_samples"] == 65536 and
                all(card[key] == float(r["archived_" + col]) for col, key in fields.items()),
                "Wrong archived estimate")
        same = all(abs(float(r["replay_" + col]) - card[key]) <= 1e-12 for col, key in fields.items())
        require(str(same) == r["estimates_match"], "Incorrect production comparison")
        matches += int(same)
    return matches


def check_lattice(table, evidence, *, proposal=False):
    """Validate both replay tables and return counts only for complete seed pairs."""
    counts, seen = {}, set()
    for r in table:
        n, seed, burn = (int(r[k]) for k in ("pr", "seed", "sweeps"))
        key = f"{n}-{seed}-{burn}"
        require(n in ARCHIVED and seed in reference(n, proposal) and burn in (1, 256)
                and key in evidence and key not in seen, f"Unexpected lattice replay {key}")
        seen.add(key)
        doc, pin = evidence[key], recheck.checkpoint(n)
        require(doc.get("proposal_commit") == (PROPOSAL if proposal else None)
                and doc.get("result_blob") == (RESULT_BLOB if proposal else None),
                f"Wrong source for replay {key}")
        require(all(str(doc[k]) == v for k, v in r.items()), f"Replay disagrees with CSV {key}")
        require(doc["diagnostic_only"] is True and doc["claim_ready"] is False
                and doc["variant"] == "first" and doc["requested_sweeps"] == burn
                and doc["state_hash"] == {64: "47511f6e877b2d19", 85: "ecfd1bf158bc4733"}[n]
                and all(doc[k] == pin[k] for k in ("weights_sha256", "instance_sha256", "state_sha256"))
                and RELEASES.get(doc["verifier"]) == doc["source_sha256"]
                and doc["chains"] == 64 and doc["samples"] == (8192 if n == 64 else 131072)
                and doc["stop"] == "target" and doc["repeat_check"]["pass"] is True
                and doc["local_energy_checks"] and all(c["pass"] is True for c in doc["local_energy_checks"]),
                f"Wrong lattice state, method or checks {key}")
        blocks = doc["blocks_per_site"]
        require(len(blocks)*32*64 == doc["samples"] and math.isfinite(doc["energy"])
                and math.isclose(math.fsum(blocks)/len(blocks), doc["energy"], rel_tol=0, abs_tol=1e-12)
                and 0 < doc["sigma"] < math.inf, f"Invalid lattice estimate {key}")
        for field, archived in zip(("energy", "sigma"), reference(n, proposal)[seed]):
            require(doc["archived_"+field] == archived
                    and doc[field+"_matches"] is (abs(doc[field]-archived) <= 1e-12),
                    f"Incorrect archived match {key}")
        counts.setdefault((str(n), burn), []).append(doc["energy_matches"] and doc["sigma_matches"])
    require(seen == evidence.keys(), "Missing lattice rows")
    return {k: sum(v) for k, v in counts.items() if len(v) == 2}


def checklist():
    aliases = recheck.resubmissions()
    primary = {r["pr"]: r for p in (recheck.TABLE, recheck.CLOSED)
               for r in rows(p) if r["category"] != "exact-ising-rechecked"}
    cards = {r["pr"]: r for r in rows(HERE / "accelerated.csv")}
    lengths = rows(HERE / "burn_lengths.csv")
    diagnostics = {r["pr"]: r for r in rows(HERE / "sampled_heg.csv")}
    spin = {r["pr"]: r for r in rows(HERE / "netket.csv")}
    repeats = {r["pr"]: r for r in rows(HERE / "spin_repeats.csv")}
    hubbard = {r["pr"]: r for r in rows(HERE / "hubbard_windows.csv")}
    lattice = check_lattice(rows(HERE / "lattice.csv"), json.loads((HERE / "lattice.json").read_text()))
    proposed = check_lattice(rows(HERE / "proposal_lattice.csv"),
                             json.loads((HERE / "proposal_lattice.json").read_text()), proposal=True)
    tuning = rows(HERE / "tuning.csv")
    production = rows(HERE / "production.csv")
    require(all(r["pr"] in cards and r["kernel"] in ("old", "fixed") for r in production),
            "Unexpected production replay")
    for n in sorted(primary.keys() | cards.keys(), key=int):
        row = recheck.checkpoint(n, q04=n in cards)
        target = row["weights_sha256"]
        previous = target != recheck.checkpoint(n)["weights_sha256"]
        if n in primary:
            require(not previous, f"Separate the two checkpoints for #{n}")
            group = "original " + row["pr_status"]
        elif row["category"].startswith("capped-"):
            group = "earlier capped"
        else:
            group = "other accelerated"
        warm = [r for r in lengths if r["pr"] == n]
        replay = [r for r in tuning if r["pr"] == n]
        full = [r for r in production if r["pr"] == n]
        details = [d[n] for d in (diagnostics, spin, repeats, hubbard) if n in d]
        require(all(r["checkpoint_sha256"] == target for r in replay + details + full)
                and all(r["matched_checkpoint_sha256"] == target for r in warm),
                f"Evidence for another checkpoint on #{n}")
        if n in cards:
            require(len(warm) == 2 and len(replay) in (0, 2), f"Expected two seeds on #{n}")
        attempt_files = sorted(HERE.glob(n + "-*-pair.json")) + list(HERE.glob(n + "-pair.json"))
        yield dict(pr=n, also_reported_by="|".join(p for p, source in aliases.items() if source == n),
                   instance=row["instance"], group=group, initial_reason=row["category"],
                   superseded=previous, checkpoint_sha256=target, code_commit=row["code_commit"],
                   q04_combination=cards.get(n, {}).get("verified", ""),
                   q04_would_continue=sum(r["would_continue"] == "True" for r in warm) if warm else "",
                   fixed_step_matches=sum(r["corrected_match"] == "True" for r in replay) if replay else "",
                   old_step_matches=sum(r["old_match"] == "True" for r in replay) if replay else "",
                   fixed_estimate_matches=retained_matches(full, "fixed", replay),
                   old_estimate_matches=retained_matches(full, "old", replay),
                   sampled_heg=n in diagnostics, netket_windows=n in spin, spin_repeat=n in repeats,
                   hubbard_windows=n in hubbard,
                   one_sweep_matches=lattice.get((n, 1), ""), full_warmup_matches=lattice.get((n, 256), ""),
                   proposal_one_sweep_matches=proposed.get((n, 1), ""),
                   proposal_full_warmup_matches=proposed.get((n, 256), ""),
                   **research_result(dict(row, superseded=previous), attempt_files))


if __name__ == "__main__":
    data = list(checklist())
    writer = csv.DictWriter(sys.stdout, fieldnames=list(data[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
