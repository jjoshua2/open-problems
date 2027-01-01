"""Recover frozen pairs from raw job logs into a new directory, one attempt per log.

Use --require remote for all 68 scheduled remote pairs, or --require all with
the local #229 fixture too. Without --require only PRs with CARD lines are checked.
Exit 0 means all requested pairs passed, 1 denotes a reported failure and 2
denotes missing, partial or inconsistent evidence. A consistent receipt is not
authentication or a fresh scientific review. Inspect the job and its artifacts.
"""
from pathlib import Path
import argparse
import base64
import collections
import csv
import gzip
import hashlib
import json
import math
import re
import zlib

HERE = Path(__file__).resolve().parent
CARD = re.compile(r"\bCARD (\d+) (first|second|summary|entry|plan|first\.diagnostics|second\.diagnostics)\.json (\d+) (\S+)\s*$")
# Actual workflow heads and research.source_digest, independent of the current checkout.
GAS = "3ed2ca8b3f551ffc489cb9070847cacaa5750ce34fb511013160ed021c9bbd15"
FINAL = "c1117cc4556c0ef971a74cd15aa19d87a7aaa1cac1c232415f6e3dfaac3a8842"
RUNS = {
    "mpo": ("eb8bc27f34ef458c479f827a213d467dfac4f747",
            "297b9bf78fdc139ad5cb40b0227d54ef021bf3764dece1c1c171022a3b745797", 20270000, 4),
    "local": ("f45d8c2faf121647efd80cc21e8c5f77ecd67b62", GAS, 20270000, 4),
    "gas": ("c891214b39fe8553cf8048f8b17064a99b8b651e", GAS, 20290000, 4),
    "flags": ("50ee1029e4e97caefa72a4374622e18d5e417d93", FINAL, 20310000, 2.65),
    "control": ("18af0d5021300c54513496ca61153089d1d2abf0", FINAL, 20290000, 2.65),
}
# Only this separate runtime can supply the memory-limited #523 recovery.
# The old failed attempt continues to use the original MPO pin.
RECOVERY_523 = ("a1b6772e3de020f549a8d56dc3c957336804bb4c",
                "e6ebdf7aa2ea17abe4a3de4c26d0f1cb205e2717138ba6520cb4fdbce67f084c")

# One split attempt with the same scorer digest as flags. The orchestration
# commit, plan and job are different. Never treat the first handoff as a pair.
RECOVERY_17 = "43132af71effbc1088281e8a71705c8110becaf1"

RECOVERY_495 = "4ea6edbf2b1e4986d86e7af13690738b8fb89207"
CAPPED_495 = "59524b08b321274e66676b2c24bac885bc24294c809ee6d3befe59c6f1ded90c"

MEASUREMENTS = ("instance_id", "hamiltonian_sha256", "seed", "energy_per_site", "sigma_per_site",
                "status", "qualified", "n_samples", "wall_s", "state_hash", "variant", "verifier")


def check(ok, why):
    if not ok:
        raise ValueError(why)


def table(name):
    with (HERE / name).open(newline="") as f:
        return list(csv.DictReader(f))


# Instance hashes in receipts_pins are research.fingerprint of the JSON parsed
# from each manifest's digest-checked instance. Hamiltonian hashes omit rows
# and state_orbitals and include the floating-point divisor. Other source
# hashes are those of state.py in the workflow manifests.
PINS = {int(r["pr"]): r for r in table("receipts_pins.csv")}
ARCHIVE = {int(r["pr"]): r for r in table("inventory.csv") if int(r["pr"]) in PINS}


def decode(chunks):
    parts, offset = [], 0
    for pos, part in sorted(chunks.items()):
        check(pos == offset, "missing chunk")
        offset += len(part)
        parts.append(part)
    raw = gzip.decompress(base64.b64decode("".join(parts), validate=True))
    obj = json.loads(raw)
    check(isinstance(obj, dict), "expected a JSON object")
    return raw, obj


def number(x):
    return type(x) in (float, int) and math.isfinite(x)


def check_estimate(card, div):
    for key in ("energy", "sigma"):
        per, total = card[key + "_per_site"], card[key + "_total"]
        check(number(per) and number(total) and (key != "sigma" or min(per, total) >= 0)
              and math.isclose(per * div, total, rel_tol=1e-12), "invalid " + key)


def check_combination(pair, entry, div):
    a, b = pair
    ea, eb = a["energy_per_site"], b["energy_per_site"]
    sa, sb = a["sigma_per_site"], b["sigma_per_site"]
    check((sa == 0) == (sb == 0), "incompatible errors")
    if sa == 0:
        check(abs(ea - eb) <= 1e-11 * max(1., abs(ea)), "deterministic disagreement")
        e, s, z = ea / 2 + eb / 2, 0., 0.
    else:
        scale = min(sa, sb)
        wa, wb = (scale / sa) ** 2, (scale / sb) ** 2
        e = (wa * ea + wb * eb) / (wa + wb)
        s = scale / math.sqrt(wa + wb)
        z = abs(ea - eb) / math.hypot(sa, sb)
        if z > 2.5:
            tol = min(1e-8 * max(1., abs(a["energy_total"]), abs(b["energy_total"])), 1e-6)
            check(a["instance_id"].startswith("HEG") and
                  max(math.sqrt(c["variance_total"]) for c in pair) <= tol and
                  abs(ea - eb) <= tol / div == entry.get("constant_local_energy_tolerance"),
                  "sampler disagreement")
            e, s = ea / 2 + eb / 2, max(math.hypot(sa, sb), abs(ea - eb))
    for k, expected in (("energy_per_site", e), ("sigma_per_site", s), ("agreement_sigmas", z)):
        check(number(entry[k]) and math.isclose(entry[k], expected, rel_tol=1e-12), "wrong combined " + k)


def accelerated(c):
    return "heg_kernel" in c or bool((c.get("speedups", {}).get("heg_kernel") or {}).get("used"))


def unreliable(c):
    values = c.get("values", {})
    alpha = values.get("alpha")
    return (number(alpha) and alpha < 2 or values.get("concentrated_influence") is True or
            any(g.get("name") == "tails" and "sigma unreliable" in str(g.get("detail", ""))
                for g in c.get("gates", [])))


def validate(pr, group):
    """Return a distinct outcome for sound passes, reported failures and lost evidence."""
    check(pr in PINS, "not in a frozen workflow")
    row, pin = ARCHIVE[pr], PINS[pr]
    route = pin["workflow"]
    mps = route in ("mpo", "local")
    inst = row["instance"]
    commit, digest, offset, hours = RUNS[route]
    seeds = [offset + pr, offset + 10000 + pr]
    if "plan" not in group:
        return "partial", "missing plan"
    plan = group["plan"]
    meta = plan["provenance"]
    recovered = pr == 523 and meta.get("verifier_commit") == RECOVERY_523[0]
    if recovered:
        commit, digest = RECOVERY_523
    if pr == 17 and meta.get("verifier_commit") == RECOVERY_17:
        commit, hours = RECOVERY_17, 5.25
        check(plan["inputs"] == ["--state", "jax:original/state.py:build", "--params",
                                 "original/params.npz", "--chunk-size", "8"]
              and plan["continues"] is True and plan["instance_file"] == "original/instance.json"
              and plan["runtime"]["env"]["JAX_ENABLE_X64"] == "1"
              and meta["heg_workers"] == "auto" and meta["heg_crowding"] is True
              and meta["heg_spin_order"] is True and meta["heg_spin_swaps"] is True,
              "wrong #17 recovery plan")
    if pr == 495 and meta.get("verifier_commit") == RECOVERY_495:
        commit = RECOVERY_495
        check(plan["inputs"] == ["--state", "jax:original/state.py:build", "--params",
                                 "original/params.npz", "--chunk-size", "4"]
              and plan["continues"] is True and plan["instance_file"] == "original/instance.json"
              and plan["runtime"]["env"]["JAX_ENABLE_X64"] == "1"
              and plan["runtime"]["env"]["OMP_NUM_THREADS"] == "4" and plan["runtime"]["cores"] >= 4
              and meta["heg_workers"] == "auto" and meta["heg_crowding"] is True
              and meta["heg_spin_order"] is True and meta["heg_spin_swaps"] is True,
              "wrong #495 recovery plan")
    check(plan["instance_id"] == inst and plan["mode"] == "research" and plan["seeds"] == seeds
          and plan["max_hours"] == hours and meta["verifier_commit"] == commit
          and meta["verifier_sha256"] == digest and meta["instance_sha256"] == pin["instance_sha256"]
          and meta["checkpoint_sha256"] == row["checkpoint_sha256"], "wrong inputs, seeds or verifier")
    if mps:
        check(plan["inputs"][0] == "--mps" and meta["plain"] is False, "wrong MPO plan")
    else:
        check(meta["framework"] == row["framework"] and meta["entry_point"] == "build"
              and meta["state_file_sha256"] == pin["state_file_sha256"]
              and meta["kernel_sha256"] is None and meta["refresh"] is False, "wrong state")
        if inst.startswith("HEG"):
            check(meta["speedups"] == ("off" if route == "control" else "auto"), "wrong HEG plan")
        elif not inst.startswith("Hubbard"):
            check(meta["spin_batch"] == 512 and meta["spin_compact"] is True, "wrong spin plan")
    for name, seed in zip(("first", "second"), seeds):
        if name in group:
            c = group[name]
            check(c["instance_id"] == inst and c["seed"] == seed and c["research"] == meta,
                  "wrong " + name + " measurement")
            if commit == RECOVERY_495 and c.get("heg_kernel"):
                k = c["heg_kernel"]
                check(k["name"] == "capped3d" and k["sources_sha256"] == CAPPED_495
                      and k["verifier_commit"] == commit, "unexpected #495 kernel")
    if "summary" not in group:
        return "partial", "missing summary"
    summary = group["summary"]
    if summary["passed"] is False:
        check(isinstance(summary["problems"], list), "wrong failure summary")
        stage = summary.get("failed_stage", "combine")
        check(stage in ("first", "second", "combine"), "unknown failed stage")
        needed = set()
        if stage != "first":
            needed.add("first")
        if stage == "combine":
            needed.add("second")
        if "failed_stage" not in summary:
            needed.add("entry")
        if "score" in summary:
            needed.add(stage)
        if needed - group.keys():
            return "partial", f"failure reported at {stage}, missing {sorted(needed - group.keys())}"
        return "failed", f"{stage} {summary['problems']}"
    check(summary["passed"] is True and summary["problems"] == [], "inconsistent pass")
    missing = {"first", "second", "entry"} - group.keys()
    if missing:
        return "partial", f"missing {sorted(missing)}"
    pair = group["first"], group["second"]
    entry = group["entry"]
    div = int(pin["divisor"])
    for c, label in zip(pair, ("first", "second")):
        check_estimate(c, div)
        check(c["qualified"] is True and c["status"] in ("pass", "warn") and c["state_hash"]
              and c["full_budget"] is True and type(c["n_samples"]) is int
              and c["gates"] and all(g.get("status") != "fail"
                                    for g in c["gates"] + c.get("physics_gates", []))
              and c["hamiltonian_sha256"] == pin["hamiltonian_sha256"]
              and c["verifier"] == entry["verifier"], "unqualified or mismatched " + label)
        if mps:
            if recovered:
                mem = c["cost"]["spin_sampling"]
                check(0 < mem["gb"] <= mem["limit_gb"] <= 8
                      and type(mem["max_rows"]) is int and mem["max_rows"] >= 512,
                      "wrong #523 memory controls")
            sampling = c["sampling"]
            passed = {g["name"] for g in c["gates"] if g["status"] == "pass"}
            check({"gauge", "sampling"} <= passed and c["deterministic"] is True
                  and sampling["seed"] == c["seed"] and sampling["n_samples"] == c["n_samples"] >= 512
                  and abs(c["log_norm"] - sampling["qr_log_norm_squared"]) <= 1e-8, "wrong MPO evidence")
            check(c["kind"] == "mps" and c["state_hash"] == row["checkpoint_sha256"]
                  and c["sigma_per_site"] == 0, "wrong MPS score")
        else:
            identity = dict(hamiltonian=pin["hamiltonian_sha256"], variables=c["parameter_hash"],
                            source={k: meta.get(k) for k in ("framework", "state_file_sha256",
                                    "entry_point", "checkpoint_sha256", "orbitals_sha256")})
            payload = json.dumps(identity, sort_keys=True, separators=(",", ":"), allow_nan=False)
            check(c["state_hash"] == hashlib.sha256(payload.encode()).hexdigest(), "state identity mismatch")
            minimum = 131072 if inst.startswith("Hubbard") else 65536
            check(c["n_samples"] >= c["budget_samples"] >= minimum
                  and c["stop"] in ("budget", "target"), "incomplete budget")
            check(c.get("kind") != "mps" and c["variant"] == label, "wrong sampler")
    check(pair[0]["state_hash"] == pair[1]["state_hash"], "different states")
    check(entry["instance_id"] == inst and entry["problems"] == [] and entry["research"] == meta
          and entry["measurements"] == [{k: c.get(k) for k in MEASUREMENTS} for c in pair],
          "entry does not describe these measurements")
    check(entry["variants"] == ["first", "first" if mps else "second"]
          and entry["second_sampler"] is (not mps), "inconsistent sampler labels")
    check_estimate(entry, div)
    check_combination(pair, entry, div)
    for k in ("energy_per_site", "sigma_per_site", "agreement_sigmas"):
        check(number(summary[k]) and summary[k] == entry[k], "summary differs in " + k)
    warnings = [[g["name"] for g in c.get("gates", []) + c.get("physics_gates", [])
                 if g.get("status") == "warn"] for c in pair]
    bad = [c["seed"] for c in pair if unreliable(c)]
    check(summary["warnings"] == warnings and summary["unreliable_sigma_seeds"] ==
          entry["unreliable_sigma_seeds"] == bad, "inconsistent diagnostics")
    check(summary["burn_cap_seeds"] == [c["seed"] for c in pair if c.get("burn_cap_reached")]
          and summary["skipped_kernel_check_seeds"] ==
          [c["seed"] for c in pair if any(g.get("skipped") for g in c.get("kernel_checks", []))],
          "inconsistent burn cap or kernel checks")
    fast = any(map(accelerated, pair))
    if fast:
        check(inst.startswith("HEG") and route != "control" and summary["mode"] == "accelerated"
              and entry["evidence"] == "accelerated" and entry["accelerated_pair"] is True
              and entry["verified"] is entry["claim_ready"] is entry["new_record"] is False
              and summary["verified"] is summary["claim_ready"] is False, "wrong accelerated verdict")
    else:
        check(summary["mode"] == "research" and entry["evidence"] == "research only"
              and entry["verified"] is True and not entry.get("accelerated_pair")
              and (entry["claim_ready"] is True or "provisional" in entry or "listed_energies" in entry),
              "wrong research verdict")
    return ("accelerated" if fast else "verified",
            f"{entry['energy_per_site']} {entry['sigma_per_site']} warnings {warnings} unreliable {bad}")


def timeout_receipt(pr, path, group):
    """Only the named, digest-checked artifact gaps can enter the ledger without a verdict."""
    matches = [r for r in table("timeouts.csv") if r["pr"] == str(pr)
               and path == HERE / "jobs" / r["run"] / r["job"] / str(pr)]
    check(len(matches) == 1 and set(group) == {"plan"}, "unrecognized partial attempt")
    row = matches[0]
    check(row["run"] == "53057245032" and row["step_minutes"] == "335"
          and row["artifact"].isdigit() and re.fullmatch("[0-9a-f]{64}", row["zip_sha256"])
          and group["plan"].get("spin_diagnostics") is True, "invalid timeout source")
    check({p.name for p in path.iterdir()} == {"plan.json", "first-start.txt"}, "unexpected timeout files")
    for name, key in (("plan.json", "plan_sha256"), ("first-start.txt", "start_sha256")):
        check(hashlib.sha256((path / name).read_bytes()).hexdigest() == row[key],
              "artifact file changed: " + name)
    return "335-minute step timeout, no scorecard or passive spin report, artifact " + row["artifact"]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("logs", type=Path, nargs="+")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--require", choices=[*RUNS, "remote", "all"])
    args = ap.parse_args()
    chunks = collections.defaultdict(lambda: collections.defaultdict(dict))
    errors, source = {}, {}
    for log in args.logs:
        for line in log.read_text(errors="replace").splitlines():
            m = CARD.search(line)
            if not m:
                continue
            pr, name, pos, encoded = m.groups()
            pr = int(pr)
            if source.setdefault(pr, log) != log:
                errors[pr] = "multiple logs for one PR, keep attempts separate"
            if chunks[pr][name].setdefault(int(pos), encoded) != encoded:
                errors[pr] = "conflicting chunks"
    expected = {pr for pr, pin in PINS.items() if args.require in ("all", pin["workflow"])
                or (args.require == "remote" and pin["workflow"] != "local")}
    if not chunks and not expected:
        ap.error("No CARD receipts. Check job status, raw logs and artifacts.")
    args.out.mkdir(parents=True, exist_ok=False)
    counts = collections.Counter()
    for pr in sorted(chunks.keys() | expected):
        try:
            check(pr not in errors, errors.get(pr))
            records = {name: decode(parts) for name, parts in chunks[pr].items()}
            status, detail = validate(pr, {k: v[1] for k, v in records.items()})
        except (ValueError, KeyError, IndexError, TypeError, AttributeError, ArithmeticError,
                EOFError, OSError, zlib.error) as exc:
            status, detail = "invalid", str(exc)
        else:
            if records and status != "partial":
                dest = args.out / str(pr)
                dest.mkdir()
                for name, (raw, _) in records.items():
                    (dest / (name + ".json")).write_bytes(raw)
        print(pr, ARCHIVE.get(pr, {}).get("instance", "unknown"), status, detail)
        counts[status] += 1
    print("Outcomes", dict(counts))
    return 2 if counts["invalid"] or counts["partial"] else int(bool(counts["failed"]))


if __name__ == "__main__":
    raise SystemExit(main())
