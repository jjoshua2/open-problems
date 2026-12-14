#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Reproduce the saved HEG2D statistical audit without generating new samples.

Requires NumPy and SciPy. Example from the neural research directory:

    python refinement/audit_statistics.py \
        --bridge refinement/bf2_bridge.npz \
        --bridge-report refinement/bf2_bridge.json \
        --direct refinement/bf2_direct.json \
        --neural-scores verification/score-981265.json verification/score-981266.json \
        --out refinement/statistics-review.json

Supply the actual archived score paths if they differ. Bootstrap resamples whole
independent chains, retaining all observed dependence within each chain. The
custom rank-normalized split R-hat values are auxiliary audit diagnostics, NOT
official verifier gates. Production energy estimates are never trimmed; tail
deletions below are explicitly sensitivity diagnostics only.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import norm, rankdata


def delta_and_influence(values):
    """Two self-normalized ratios and their difference influence function."""
    e0, e1, fraction = values.transpose(2, 0, 1)
    m0 = np.mean(fraction * e0) / np.mean(fraction)
    m1 = np.mean((1 - fraction) * e1) / np.mean(1 - fraction)
    influence = (
        (1 - fraction) / np.mean(1 - fraction) * (e1 - m1)
        - fraction / np.mean(fraction) * (e0 - m0)
    )
    return m1 - m0, influence


def custom_rank_split_rhat(values):
    """Auxiliary rank-normalized split/folded R-hat, not a verifier gate."""
    half = values.shape[1] // 2
    split = np.concatenate([values[:, :half], values[:, half:]], axis=0)

    def basic(x):
        n = x.shape[1]
        between = n * x.mean(axis=1).var(ddof=1)
        within = x.var(axis=1, ddof=1).mean()
        return float(np.sqrt(((n - 1) / n * within + between / n) / within))

    def rank_normalize(x):
        ranks = rankdata(x.ravel()).reshape(x.shape)
        return norm.ppf((ranks - 0.375) / (x.size + 0.25))

    return {
        "bulk": basic(rank_normalize(split)),
        "folded": basic(rank_normalize(np.abs(split - np.median(split)))),
    }


def audit_bridge(values, bridge_report, bootstrap_seed, bootstrap_replicates):
    if values.ndim != 3 or values.shape[2] != 3:
        raise ValueError("Expected bridge values with shape (chains, samples, 3).")
    if values.shape[0] < 3 or values.shape[1] % 2:
        raise ValueError("Need at least three chains and an even sample count.")
    if not np.isfinite(values).all():
        raise ValueError("Bridge array contains nonfinite values.")

    e0, e1, fraction = values.transpose(2, 0, 1)
    chains, samples = fraction.shape
    a0 = fraction.sum(axis=1)
    b0 = (fraction * e0).sum(axis=1)
    a1 = (1 - fraction).sum(axis=1)
    b1 = ((1 - fraction) * e1).sum(axis=1)
    m0 = b0.sum() / a0.sum()
    m1 = b1.sum() / a1.sum()
    delta = m1 - m0

    leave = (b1.sum() - b1) / (a1.sum() - a1) - (b0.sum() - b0) / (a0.sum() - a0)
    bias = (chains - 1) * (leave.mean() - delta)
    jackknife_sem = np.sqrt((chains - 1) / chains * np.sum((leave - leave.mean()) ** 2))

    rng = np.random.default_rng(bootstrap_seed)
    indices = rng.integers(chains, size=(bootstrap_replicates, chains))
    bootstrap = (
        b1[indices].sum(axis=1) / a1[indices].sum(axis=1)
        - b0[indices].sum(axis=1) / a0[indices].sum(axis=1)
    )

    w0 = fraction / fraction.mean()
    w1 = (1 - fraction) / (1 - fraction).mean()
    influence0 = w0 * (e0 - m0)
    influence1 = w1 * (e1 - m1)
    influence = influence1 - influence0
    chain_means = influence.mean(axis=1)
    first_delta, first_influence = delta_and_influence(values[:, : samples // 2])
    last_delta, last_influence = delta_and_influence(values[:, samples // 2 :])
    change = last_delta - first_delta
    drift_sem = (last_influence.mean(axis=1) - first_influence.mean(axis=1)).std(ddof=1) / np.sqrt(chains)
    reported_sem = bridge_report["delta_sem"]

    report = {
        "n_chains": chains,
        "samples_per_chain": samples,
        "baseline": m0,
        "candidate": m1,
        "delta": delta,
        "reported_sem": reported_sem,
        "independent_chain_influence_sem": chain_means.std(ddof=1) / np.sqrt(chains),
        "chain_jackknife_sem": jackknife_sem,
        "chain_jackknife_bias": bias,
        "chain_jackknife_bias_corrected_delta": delta - bias,
        "chain_bootstrap_se": bootstrap.std(ddof=1),
        "chain_bootstrap_percentile_95": np.quantile(bootstrap, [0.025, 0.975]).tolist(),
        "chain_bootstrap_mean_bias": bootstrap.mean() - delta,
        "leave_one_chain_out_delta_range": [leave.min(), leave.max()],
        "iid_sem_for_comparison": influence.std(ddof=1) / np.sqrt(chains * samples),
        "reported_implied_effective_samples": float(influence.var(ddof=1) / reported_sem**2),
        "influence_rhat": custom_rank_split_rhat(influence),
        "weight_rhat": custom_rank_split_rhat(fraction),
        "e0_rhat": custom_rank_split_rhat(e0),
        "e1_rhat": custom_rank_split_rhat(e1),
        "first_half_delta": first_delta,
        "second_half_delta": last_delta,
        "half_change": change,
        "half_change_independent_chain_sem": drift_sem,
        "half_change_z": change / drift_sem,
        "weight_stats": {
            "base_min": float(w0.min()),
            "base_max": float(w0.max()),
            "candidate_min": float(w1.min()),
            "candidate_max": float(w1.max()),
            "base_ess_fraction": float(1 / np.mean(w0**2)),
            "candidate_ess_fraction": float(1 / np.mean(w1**2)),
        },
        "influence_quantiles": np.quantile(influence, [0, 0.001, 0.01, 0.5, 0.99, 0.999, 1]).tolist(),
        "largest_chain_leave_out_shift_in_reported_sem": float(np.max(np.abs(leave - delta)) / reported_sem),
    }

    # Reproduce the additional diagnostic calculation separately, as in the
    # original audit. This uses mean-form ratios and may differ at roundoff.
    md0 = np.mean(fraction * e0) / np.mean(fraction)
    md1 = np.mean((1 - fraction) * e1) / np.mean(1 - fraction)
    diagnostic_influence = (
        (1 - fraction) / np.mean(1 - fraction) * (e1 - md1)
        - fraction / np.mean(fraction) * (e0 - md0)
    )
    weight_drift = fraction[:, samples // 2 :].mean(axis=1) - fraction[:, : samples // 2].mean(axis=1)
    weight_drift_sem = weight_drift.std(ddof=1) / np.sqrt(chains)
    extra = {
        "mixture_fraction_first_half": float(fraction[:, : samples // 2].mean()),
        "mixture_fraction_second_half": float(fraction[:, samples // 2 :].mean()),
        "mixture_half_change": float(weight_drift.mean()),
        "mixture_half_change_sem": float(weight_drift_sem),
        "mixture_half_change_z": float(weight_drift.mean() / weight_drift_sem),
        "mixture_chain_mean_range": [float(fraction.mean(axis=1).min()), float(fraction.mean(axis=1).max())],
        "mixture_mean_chain_sem": float(fraction.mean(axis=1).std(ddof=1) / np.sqrt(chains)),
        "fraction_delta_chain_correlation": float(np.corrcoef(fraction.mean(axis=1), diagnostic_influence.mean(axis=1))[0, 1]),
        "delta_first_half_chain_sem": float(diagnostic_influence[:, : samples // 2].mean(axis=1).std(ddof=1) / np.sqrt(chains)),
        "delta_second_half_chain_sem": float(diagnostic_influence[:, samples // 2 :].mean(axis=1).std(ddof=1) / np.sqrt(chains)),
    }
    flat = values.reshape(-1, 3)
    order = np.argsort(np.abs(diagnostic_influence.ravel()))[::-1]
    sensitivity = []
    for count in [1, 5, 10, 37]:
        if count >= len(flat):
            continue
        use = np.ones(len(flat), dtype=bool)
        use[order[:count]] = False
        a, b, f = flat[use].T
        deleted_delta = np.mean((1 - f) * b) / np.mean(1 - f) - np.mean(f * a) / np.mean(f)
        sensitivity.append({
            "removed_largest_abs_influence_count": count,
            "delta": float(deleted_delta),
            "shift": float(deleted_delta - delta),
        })
    extra["tail_deletion_diagnostics_only"] = sensitivity
    report["additional_diagnostics"] = extra
    return report


def audit_neural(scores, baseline, baseline_sem, listed, listed_sem):
    if len(scores) != 2 or scores[0]["seed"] == scores[1]["seed"]:
        raise ValueError("Provide exactly two distinct-seed neural scorecards.")
    energies = np.array([score["energy_per_site"] for score in scores])
    sems = np.array([score["sigma_per_site"] for score in scores])
    weights = 1 / sems**2
    pooled = np.average(energies, weights=weights)
    pooled_sem = np.sqrt(1 / weights.sum())
    return {
        "seeds": [score["seed"] for score in scores],
        "energies": energies.tolist(),
        "sems": sems.tolist(),
        "qualified": [score["qualified"] for score in scores],
        "status": [score["status"] for score in scores],
        "combined_mean": float(pooled),
        "combined_sem": float(pooled_sem),
        "cross_seed_z": float(abs(energies[0] - energies[1]) / np.hypot(*sems)),
        "vs_base_delta": float(pooled - baseline),
        "vs_base_sigma": float(np.hypot(pooled_sem, baseline_sem)),
        "vs_base_z": float((baseline - pooled) / np.hypot(pooled_sem, baseline_sem)),
        "vs_listed_vmc_percent_lower": float((listed - pooled) / abs(listed) * 100),
        "vs_listed_vmc_z": float((listed - pooled) / np.hypot(pooled_sem, listed_sem)),
        "warnings": {
            str(score["seed"]): [gate for gate in score["gates"] if gate["status"] != "pass"]
            for score in scores
        },
        "physics_all_pass": [all(gate["pass"] for gate in score["physics_gates"]) for score in scores],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--bridge", type=Path, required=True, help="Saved bridge NPZ containing values[chain, sample, 3].")
    parser.add_argument("--bridge-report", type=Path, required=True, help="Original bf2_bridge.json containing its reported SEMs.")
    parser.add_argument("--direct", type=Path, required=True, help="Original bf2_direct.json containing the independent direct measurement.")
    parser.add_argument("--neural-scores", type=Path, nargs=2, required=True, metavar=("SEED1_JSON", "SEED2_JSON"))
    parser.add_argument("--bootstrap-seed", type=int, default=194057)
    parser.add_argument("--bootstrap-replicates", type=int, default=20000)
    parser.add_argument("--baseline", type=float, default=-0.019800011850649828, help="Earlier 49-parameter official combined estimate, Ha/electron.")
    parser.add_argument("--baseline-sem", type=float, default=4.7673225015715343e-7)
    parser.add_argument("--listed-vmc", type=float, default=-0.019659)
    parser.add_argument("--listed-vmc-sem", type=float, default=0.000004)
    parser.add_argument("--out", type=Path, help="Optional JSON output file; the JSON is also printed to stdout.")
    args = parser.parse_args()

    with np.load(args.bridge, allow_pickle=False) as z:
        values = z["values"]
    bridge_report = json.loads(args.bridge_report.read_text())
    direct = json.loads(args.direct.read_text())[0]
    scores = [json.loads(path.read_text()) for path in args.neural_scores]
    report = {
        "bridge": audit_bridge(values, bridge_report, args.bootstrap_seed, args.bootstrap_replicates),
        "neural_official": audit_neural(scores, args.baseline, args.baseline_sem, args.listed_vmc, args.listed_vmc_sem),
    }
    pooled = report["neural_official"]["combined_mean"]
    pooled_sem = report["neural_official"]["combined_sem"]
    report["direct_consistency"] = {
        "candidate_direct": direct["mean"],
        "candidate_direct_sem": direct["sem"],
        "vs_bridge_candidate_z": float((direct["mean"] - report["bridge"]["candidate"]) / np.hypot(direct["sem"], bridge_report["candidate_sem"])),
        "vs_neural_official_delta": float(direct["mean"] - pooled),
        "vs_neural_official_z": float((pooled - direct["mean"]) / np.hypot(direct["sem"], pooled_sem)),
    }
    serialized = json.dumps(report, indent=2) + "\n"
    if args.out is not None:
        args.out.write_text(serialized)
    print(serialized, end="")


if __name__ == "__main__":
    main()
