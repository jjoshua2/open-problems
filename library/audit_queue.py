"""Build the December 26 checklist from the pinned index artifacts. No scoring or downloads."""
import csv
import json
import math
import sys

import recheck

HERE = recheck.Q04.parent
# Instance JSON fingerprint in the scorer includes the reference rows.
# These values are for the three paired experiments in this follow-up only.
INSTANCES = {
    "39": "8e5f9fc01eaec4b0760b7f0742b928f085d646b45e29ef5d66a8b9035125d472",
    "64": "7dc43e319b4b41ab5d8bd755e66d0c4bbece9cd4a1d52fd90e57ca33acb5cc66",
    "85": "713b88d1ce27b649a7360b66a9d7c6159be11a41f8f5207bb1118f223adff8ee",
}
RELEASES = {
    "71ff5a2be62c46ebd2417a82a247acbdadc0601e": "13434c3e47a47ce415d9933d37781e3e5d14bba1034919fb7c2db4df95ef5e39",
    "93bfcc4760c29f6d48468a032815febfd22f6ccd": "5b4c9567948585cd50097d771b58386a4c2242844010d910bfd62d0afa63c72a",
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
            and entry["verified"] is True and not entry["problems"] and not summary["problems"],
            f"Missing or inconsistent combination for #{n}")
    for card in cards:
        require(card["full_budget"] is True and card["qualified"] is True
                and card["evidence"] == "research" and card["status"] in ("pass", "warn")
                and card["n_samples"] >= card["budget_samples"]
                and not any(k in card for k in ("evaluator", "kernel_check", "compression_kernel")),
                f"Unexpected evidence on #{n}")
    for k in ("energy_per_site", "sigma_per_site"):
        require(summary[k] == entry[k] and math.isfinite(summary[k]), f"Bad estimate for #{n}")
    return outcome


def checklist():
    aliases = recheck.resubmissions()
    primary = {r["pr"]: r for p in (recheck.TABLE, recheck.CLOSED)
               for r in rows(p) if r["category"] != "exact-ising-rechecked"}
    cards = {r["pr"]: r for r in rows(HERE / "accelerated.csv")}
    lengths = rows(HERE / "burn_lengths.csv")
    diagnostics = {r["pr"]: r for r in rows(HERE / "sampled_heg.csv")}
    spin = {r["pr"]: r for r in rows(HERE / "netket.csv")}
    hubbard = {r["pr"]: r for r in rows(HERE / "hubbard_windows.csv")}
    lattice = rows(HERE / "lattice.csv")
    tuning = rows(HERE / "tuning.csv")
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
        details = [d[n] for d in (diagnostics, spin, hubbard) if n in d]
        seeds = [r for r in lattice if r["pr"] == n]
        require(all(r["weights_sha256"] == target for r in seeds), f"Wrong lattice checkpoint on #{n}")
        def matches(burn):
            kept = [r for r in seeds if int(r["sweeps"]) == burn]
            require(len({r["seed"] for r in kept}) == len(kept), f"Duplicate replay on #{n}")
            return (sum(r["energy_matches"] == r["sigma_matches"] == "True" for r in kept)
                    if kept else "")
        require(all(r["checkpoint_sha256"] == target for r in replay + details)
                and all(r["matched_checkpoint_sha256"] == target for r in warm),
                f"Evidence for another checkpoint on #{n}")
        if n in cards:
            require(len(warm) == 2 and len(replay) in (0, 2), f"Expected two seeds on #{n}")
        attempt_files = sorted(HERE.glob(n + "-*-pair.json")) + list(HERE.glob(n + "-pair.json"))
        attempts = [check_attempt(row, json.loads(p.read_text())) for p in attempt_files]
        yield dict(pr=n, also_reported_by="|".join(p for p, source in aliases.items() if source == n),
                   instance=row["instance"], group=group, initial_reason=row["category"],
                   superseded=previous, checkpoint_sha256=target, code_commit=row["code_commit"],
                   q04_combination=cards.get(n, {}).get("verified", ""),
                   q04_would_continue=sum(r["would_continue"] == "True" for r in warm) if warm else "",
                   fixed_step_matches=sum(r["corrected_match"] == "True" for r in replay) if replay else "",
                   old_step_matches=sum(r["old_match"] == "True" for r in replay) if replay else "",
                   sampled_heg=n in diagnostics, netket_windows=n in spin, hubbard_windows=n in hubbard,
                   one_sweep_matches=matches(1), full_warmup_matches=matches(256),
                   pair_attempts="|".join(p.name for p in attempt_files),
                   outcomes="|".join(attempts), research_pair_passed="passed" in attempts,
                   reproduce=f'python "$INDEX/library/recheck.py" {n}' + (" --q04" if previous else "")
                             + f' --dir runs/{n}-{target[:8]}')


if __name__ == "__main__":
    data = list(checklist())
    writer = csv.DictWriter(sys.stdout, fieldnames=list(data[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
