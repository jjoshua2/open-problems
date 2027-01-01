"""Create a per-attempt ledger from complete public replays and known failures.

Run in this directory with Python 3. Private progress files are never inputs.
A difference is relative to the frozen comparison, not the current record.
"""
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path

import read_receipts as reader
import spin_receipts

HERE = reader.HERE
ROWS = {int(r["pr"]): r for r in reader.table("pairs.csv")}
RECOVERY_RUN = "53061658974"
SPLIT_RUN = "53085787124"
FAST_RUN = "53086560365"
FIRST_17 = "164385700315"


def second_job(rows):
    # Add a recovery-second row only for the host that actually ran the
    # second scorer. CPU preflights and skipped jobs never supply cards.
    extra = [r for r in rows if r["attempt"] == "recovery-second"]
    if not extra:
        return None
    r = extra[0]
    reader.check(len(extra) == 1 and r["run"] == SPLIT_RUN and r["pr"] == "17"
                 and r["batch"] == "" and r["job"].isdigit() and r["job"] != FIRST_17,
                 "invalid #17 second job")
    return r["job"]


MANIFEST = reader.table("workflow_jobs.csv")
SECOND_17 = second_job(MANIFEST)


def jobs():
    """Bind every hosted attempt to the returned Actions job, including failed batches."""
    expected = {(r["run"], pr): r["batch"] for pr, r in ROWS.items() if r["run"] != "local"}
    expected[RECOVERY_RUN, 523] = ""
    expected[SPLIT_RUN, 17] = ""
    roles = {RECOVERY_RUN: "recovery", SPLIT_RUN: "recovery-first"}
    if any(r["run"] == FAST_RUN for r in MANIFEST):
        expected[FAST_RUN, 495] = ""
        roles[FAST_RUN] = "recovery"
    out = {}
    for r in MANIFEST:
        if r["attempt"] == "recovery-second":
            continue
        key = r["run"], int(r["pr"])
        reader.check(key not in out and expected.get(key) == r["batch"] and r["job"].isdigit()
                     and r["attempt"] == roles.get(r["run"], "original"),
                     f"wrong job manifest row {key}")
        out[key] = r["job"]
    reader.check(out.keys() == expected.keys(), "incomplete job manifest")
    reader.check(out[SPLIT_RUN, 17] == FIRST_17, "wrong first job for #17")
    return out


JOBS = jobs()


def delta_errors(row, delta, sigma, unreliable):
    # Earlier estimates were selected for a known concern. Their printed uncertainty
    # cannot support a significance claim. Exact MPO values differ by rounding.
    if (row["comparison"] != "official" or delta == "" or unreliable or sigma <= 0
            or not row["sigma"] or float(row["sigma"]) <= 0):
        return "", ""
    se = math.hypot(float(row["sigma"]), sigma)
    return se, delta / se


def interrupted_229(path):
    # This earlier killed process predates the local retry pin. Only admit the
    # exact original two files, and only as an unsuccessful attempt.
    hashes = {"plan.json": "d5cd266d9858f1d7e200fef99b20758798ed7be9095e351d3c97503a19b791b9",
              "summary.json": "4c72fb0dd6bd60089360f65d6b9eaea4330dca03f207146bf1cb1bb2076a0b16"}
    reader.check(hashes == {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in path.glob("*.json")},
                 "changed interrupted attempt")
    return "failed", "first exited -9 without a score"


def check_diagnostics(pair, summary):
    """Check the extra reports published with completed pairs at these pins."""
    reader.check(summary["nonfinite_fields_by_sampler"] == [c.get("nonfinite_fields", {}) for c in pair],
                 "nonfinite fields differ from cards")
    if any("speedups" in c for c in pair):
        reader.check(summary["speedups"] == [c.get("speedups") for c in pair], "backend mismatch")
    if pair[0].get("kind") == "mps":
        reader.check(summary["sampling_cross_check_draws"] == [c["n_samples"] for c in pair],
                     "MPO sampling counts disagree")
    if not pair[0]["instance_id"].startswith("HEG"):
        return
    for name, key in (("crowded_starts", "heg_crowding"), ("spin_order", "heg_spin_order")):
        expected = [{k: c[key].get(k) for k in ("verdict", "detail")} for c in pair]
        reader.check(summary[name] == expected, f"inconsistent {name}")
    alarms = []
    for c in pair:
        report = c["heg_diagnostics"]["kinetic"]
        if "unavailable" in report:
            alarms.append(["diagnostic_unavailable"])
            continue
        # Both frozen gas implementations use these same advisory thresholds.
        limits = {"fresh_vs_independent": .25, "recorded_vs_independent": .25, "recorded_vs_fresh": .05}
        reader.check(report["rms_alert"] == limits and report["peak_multiplier"] == 4,
                     "changed kinetic diagnostic thresholds")
        stats = report["comparisons"]
        expected = [k for k, limit in limits.items()
                    if stats[k]["rms"] > limit or stats[k]["max_abs"] > 4 * limit]
        reader.check(report["alerts"] == expected, "inconsistent kinetic advisory")
        alarms.append(expected)
    reader.check(summary["heg_advisories"] == alarms, "missing or changed kinetic advisory")


def details(pr, path):
    row = ROWS[pr]
    rel = path.relative_to(HERE)
    run = rel.parts[1] if rel.parts[0] == "jobs" else "local"
    group = {p.stem: json.loads(p.read_text()) for p in path.glob("*.json")}
    allowed = {"plan", "first", "second", "summary", "entry", "first.diagnostics", "second.diagnostics"}
    reader.check(group.keys() <= allowed, f"unexpected file in {rel}")
    meta = group["plan"]["provenance"]
    recovered = (pr == 523 and meta["verifier_commit"] == reader.RECOVERY_523[0])
    split = pr == 17 and meta["verifier_commit"] == reader.RECOVERY_17
    if split and SECOND_17 is None:
        reader.check(group.get("summary", {}).get("failed_stage") == "first"
                     and "second" not in group and "entry" not in group, "handoff is not a pair")
    fast = pr == 495 and meta["verifier_commit"] == reader.RECOVERY_495
    expected_run = FAST_RUN if fast else SPLIT_RUN if split else RECOVERY_RUN if recovered else row["run"]
    if run != expected_run:
        raise ValueError(f"wrong workflow for {rel}")
    if run != "local":
        reader.check((run, pr) in JOBS, "unmapped scoring job")
        job = SECOND_17 if split and SECOND_17 is not None else JOBS[run, pr]
        reader.check(rel.parts == ("jobs", run, job, str(pr)), f"wrong job for {rel}")
    if row["checkpoint_sha256"] != meta["checkpoint_sha256"] or [
            int(row[k]) for k in ("seed1", "seed2")] != group["plan"]["seeds"]:
        raise ValueError(f"wrong inputs for {rel}")
    status, detail = (interrupted_229(path) if pr == 229 and path.name == "interrupted"
                      else reader.validate(pr, group))
    if status == "partial":
        detail = reader.timeout_receipt(pr, path, group)
        status = "interrupted"
    ok = status in ("verified", "accelerated")
    cards = [group[tag] for tag in ("first", "second") if tag in group]
    summary = group.get("summary", {})
    if ok:
        check_diagnostics(cards, summary)
    energy = summary["energy_per_site"] if ok else ""
    sigma = summary["sigma_per_site"] if ok else ""
    delta = energy - float(row["energy"]) if ok else ""
    warnings = [",".join(g["name"] for g in c.get("gates", []) + c.get("physics_gates", [])
                         if g.get("status") == "warn") or "-" for c in cards]
    qr = [abs(c["log_norm"] - c["sampling"]["qr_log_norm_squared"])
          for c in cards if c.get("kind") == "mps" and "sampling" in c]
    z = [abs(c["sampling"]["z"]) for c in cards if c.get("kind") == "mps" and "sampling" in c]
    unreliable = [c["seed"] for c in cards if reader.unreliable(c)]
    delta_se, delta_z = delta_errors(row, delta, sigma, unreliable)
    return dict(pr=pr, instance=row["instance"], receipts=rel.as_posix(), status=status,
                comparison=row["comparison"], prior_energy=row["energy"], prior_sigma=row["sigma"],
                energy=energy, sigma=sigma, delta_per_site=delta,
                delta_se_independent=delta_se, delta_z_independent=delta_z,
                sampler_separation=summary.get("agreement_sigmas", "") if ok else "",
                warnings=" / ".join(warnings), unreliable_seeds=" ".join(map(str, unreliable)),
                burn_cap_seeds=" ".join(str(c["seed"]) for c in cards if c.get("burn_cap_reached")),
                skipped_kernel_seeds=" ".join(str(c["seed"]) for c in cards
                                              if any(g.get("skipped") for g in c.get("kernel_checks", []))),
                samples=" / ".join(str(c.get("n_samples") or 0) for c in cards),
                burn=" / ".join(str(c.get("n_burn", "-")) for c in cards),
                chains=" / ".join(str(c.get("n_chains", "-")) for c in cards),
                max_abs_qr_difference=max(qr, default=""), max_abs_sampling_z=max(z, default=""),
                variance_skipped=" / ".join(str(c.get("variance_skipped") or "-") for c in cards),
                scoring_seconds=(round(sum(c["wall_s"] for c in cards), 3) if cards
                                 and all(reader.number(c.get("wall_s")) for c in cards) else ""),
                failed_stage=("first" if status == "interrupted" else
                              "" if ok else summary.get("failed_stage", "combine")),
                failed_checks=" ".join(summary.get("failed_checks", [])),
                stop="workflow_timeout" if status == "interrupted" else " / ".join(c.get("stop") or "-" for c in cards),
                partial_energy_rows=" / ".join(str(c.get("partial_energy_rows", "-")) for c in cards),
                issue="" if ok else detail)


def sampled_cards(records):
    """Diagnostic columns for each sampled score, even if the pair failed."""
    for record in records:
        if record["comparison"] == "indexed exact":
            continue
        if record["status"] == "interrupted":
            yield dict(pr=record["pr"], measurement="first", pair_status="interrupted",
                       seed=ROWS[record["pr"]]["seed1"], stop=record["stop"], spin_report="missing")
            continue
        for label in ("first", "second"):
            path = HERE / record["receipts"] / (label + ".json")
            if not path.exists():
                continue
            c = json.loads(path.read_text())
            values = c.get("values") or {}
            gas = c.get("heg_diagnostics") or {}
            kinetic = gas.get("kinetic") or {}
            check = kinetic.get("comparisons", {}).get("recorded_vs_independent", {})
            kernel = c.get("heg_kernel") or {}
            speedups = c.get("speedups")
            fallback = speedups.get("heg_kernel", {}) if isinstance(speedups, dict) else {}
            report = path.with_suffix(".diagnostics.json")
            spin = spin_receipts.inspect(record["pr"], c, json.loads(report.read_text()) if report.exists() else None)
            yield dict(pr=record["pr"], measurement=label, card=path.relative_to(HERE).as_posix(),
                       pair_status=record["status"],
                       **{k: c.get(k) for k in ("seed", "status", "qualified", "full_budget", "evidence",
                          "stop", "n_burn", "n_chains", "n_samples", "partial_energy_rows", "wall_s",
                          "sampler", "local_energy", "compact_fallback", "spin_host_fallback")},
                       kernel=kernel.get("name"), kernel_commit=kernel.get("verifier_commit"),
                       fallback_reason=fallback.get("why_not"),
                       crowded_start=c.get("heg_crowding", {}).get("verdict"),
                       spin_order=c.get("heg_spin_order", {}).get("verdict"),
                       kinetic_checks=check.get("n"), kinetic_units=kinetic.get("units"),
                       kinetic_mean_real=check.get("mean_real"), kinetic_rms=check.get("rms"),
                       kinetic_max_abs=check.get("max_abs"), kinetic_alerts=json.dumps(kinetic.get("alerts", [])),
                       **{k: values.get(k) for k in ("e_rhat", "logabs_rhat", "ess_bulk", "ess_tail",
                          "halves_z", "geweke_z", "mser_cut_fraction", "mser_cut_z", "alpha",
                          "largest_draw_variance_share", "largest_chain_variance_share", "concentrated_influence")},
                       drift_alerts=json.dumps((values.get("paired_drift") or {}).get("alerts", [])),
                       nonfinite_fields=len(c.get("nonfinite_fields") or {}), **spin)


def main():
    runs = [(229, HERE / "mps-229" / name) for name in ("interrupted", "retry")]
    runs.extend((int(p.name), p) for p in sorted((HERE / "jobs").glob("*/*/*")) if p.is_dir())
    records = [details(pr, p) for pr, p in sorted(runs)]
    done = [x["pr"] for x in records if x["status"] in ("verified", "accelerated")]
    reader.check(len(set(done)) == len(done), "multiple accepted attempts for a single PR")
    for name, rows in (("results.csv", records), ("samplers.csv", list(sampled_cards(records)))):
        with (HERE / name).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(max(rows, key=len)), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    files = sorted([HERE / "timeouts.csv", *(HERE / "jobs").rglob("first-start.txt"),
                    *(HERE / "jobs").rglob("*.json"), *(HERE / "mps-229").rglob("*.json")])
    with (HERE / "cards.sha256").open("w") as stream:
        for p in files:
            print(hashlib.sha256(p.read_bytes()).hexdigest(), " " + p.relative_to(HERE).as_posix(), file=stream)
    mps = [x for x in records if x["comparison"] == "indexed exact" and x["status"] == "verified"]
    print("Outcomes per attempt", dict(Counter(x["status"] for x in records)))
    print("Distinct accepted pairs", len(done), "of", len(ROWS))
    print("Pairs with no stored attempt", len(ROWS.keys() - {r["pr"] for r in records}))
    print("MPO pairs", len(mps), "with any optional variance omitted",
          sum(r["variance_skipped"] != "- / -" for r in mps))
    for key in ("delta_per_site", "max_abs_qr_difference", "max_abs_sampling_z"):
        r = max(mps, key=lambda x: abs(x[key]))
        print(key, r["pr"], r[key])


if __name__ == "__main__":
    main()
