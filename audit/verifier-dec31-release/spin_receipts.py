"""Audit the passive spin reports from the frozen 50ee1029 workflow.

The report contains real per-site block moments, not the sample trace. Its
means and variances can check arithmetic, but cannot reproduce correlated SEs.
"""
import json
import math

from read_receipts import PINS, check, number


def inspect(pr, card, report):
    """Reconstruct passive warnings and real moments. Keep missed data explicit."""
    out = dict(spin_report="", spin_advisories="", spin_burn_seconds="", spin_blocks="",
               spin_earliest_warning_block="", spin_mean_residual="", spin_real_variance_residual="")
    if PINS[pr]["workflow"] != "flags" or card["instance_id"].startswith(("HEG", "Hubbard")):
        check(report is None, "unexpected spin diagnostic")
        return out
    out.update(spin_report="missing", spin_advisories=json.dumps(card.get("spin_advisories")))
    if report is None:
        return out
    r = report
    check(r["provenance"] == card["research"] and all(r[k] == card[k] for k in ("seed", "instance_id", "variant")),
          "spin report belongs to another measurement")
    check(r["mode"] == "observe" and r["early_abort"] is r["aborted"] is False
          and card["spin_screen"] is card["aborted"] is False
          and r["units"] == "real local energy per site", "wrong spin protocol")
    nc = card["n_chains"]
    check(nc == r["chains"] and r["starts"] == ["random"] * nc
          and r["budget"] == card["budget_samples"] and r["n_burn"] == 4096
          and r["max_seconds"] == 2.65 * 3600, "different spin plan")
    burn, blocks = r["burn"], r["blocks"]
    sweeps = [0] + [row["sweeps"] for row in burn]
    check(all(i < j for i, j in zip(sweeps, sweeps[1:])) and sweeps[-1] == card["n_burn"] <= r["n_burn"],
          "inconsistent spin burn")
    out.update(spin_report=r["status"], spin_burn_seconds=burn[-1]["elapsed_s"] if burn else "",
               spin_blocks=len(blocks))
    alerts = {"burn_over_cap"} if any("suggested_screen" in row for row in burn) else set()
    moments = []
    for i, block in enumerate(blocks, 1):
        check(block["block"] == i and block["steps"] == i * 16
              and block["samples"] == i * 16 * nc, "inconsistent spin block counts")
        groups = block["block_groups"]
        check(set(groups) == {"random"} and groups["random"]["chains"] == nc, "wrong spin start groups")
        g = groups["random"]
        check(number(g["mean"]) and number(g["variance"]) and g["variance"] >= 0, "invalid block moment")
        moments.append((g["mean"], g["variance"]))
        alerts.update(block["warnings"])
        if block["would_stop"]:
            alerts.add(block["would_stop"])
        if (block["warnings"] or block["would_stop"]) and not out["spin_earliest_warning_block"]:
            out["spin_earliest_warning_block"] = i
    if blocks:
        tail = r["tail_stability"]
        check((tail["chains"], tail["steps"], tail["samples"]) == (nc, 16*len(blocks), nc*16*len(blocks)),
              "inconsistent spin tail counts")
        alerts.update(tail["warnings"])
    check(sorted(alerts) == card["spin_advisories"], "inconsistent spin advisories")
    # score.evaluate relabels a target stop as budget in the absence of a precision target.
    check(r["stop"] == card["stop"] or (r["stop"], card["stop"]) == ("target", "budget"),
          "inconsistent spin stop")
    if card.get("incomplete"):
        # A stopped kernel check can count a block before it reaches SpinWatch.
        check(r["status"] == "incomplete" and not card["qualified"], "wrong incomplete spin status")
        return out
    n = card["n_samples"]
    check(r["status"] == "finished" and sweeps[-1] == r["n_burn"] and len(blocks) > 0
          and len(blocks)*16 == card["n_steps"] and nc*card["n_steps"] == n, "incomplete spin blocks")
    # All blocks have equal size. Their within-block variances use population
    # denominators. The scorer uses ddof=1 on real totals and adds Im(E_L)^2.
    mean = math.fsum(m for m, _ in moments) / len(moments)
    pop = math.fsum(v + (m-mean)**2 for m, v in moments) / len(moments)
    real = pop * int(PINS[pr]["divisor"])**2 * n / (n-1)
    recorded = card["variance_total"] - card["values"]["imag_second_moment"]
    check(math.isclose(mean, card["energy_per_site"], rel_tol=1e-12, abs_tol=1e-14), "spin mean differs")
    check(math.isclose(real, recorded, rel_tol=1e-9, abs_tol=1e-12), "spin real variance differs")
    out.update(spin_mean_residual=mean-card["energy_per_site"], spin_real_variance_residual=real-recorded)
    return out
