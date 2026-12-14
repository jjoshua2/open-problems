# SPDX-License-Identifier: Apache-2.0
"""Audit the frozen joint fit from the saved arrays. Run in joint-results."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "review"))
from audit_statistics import delta_and_influence, custom_rank_split_rhat as rhat
from analyze import analyze

initial = [371142, 486819]
confirmation = [753122, 753123]
issue12 = [913372, 913373]
exchange = [485377, 485378]
direct = [626152, 904722, 904723]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def uncertainty(x):
    # Rebuild the independent-chain and blocked SEs from the original arrays.
    errors = []
    for b in [x.shape[1], 10, 20, 50, 100, 200, 400]:
        k = x.shape[1]//b
        if k < 2 and b != x.shape[1]:
            continue
        v = x[:, :k*b].reshape(-1,b).mean(1)
        errors.append(v.std(ddof=1)/np.sqrt(v.size))
    return max(errors)


def aggregate(means, errors):
    n = len(means)
    propagated = np.linalg.norm(errors)/n
    scatter = np.std(means, ddof=1)/np.sqrt(n)
    return dict(mean=np.mean(means), per_seed=means, per_seed_sem=errors,
                propagated_sem=propagated, between_seed_sem=scatter,
                larger_sem=max(propagated, scatter))


out = {"units": "Ha/electron", "candidate_sha256": digest("joint.npz")}
paired = {}
for name, seeds in [("initial", initial), ("replication", confirmation),
                    ("issue12", issue12), ("spin_exchange", exchange)]:
    group = analyze("joint", seeds)["local"]
    for s in seeds:
        report = json.loads(Path(f"paired_{s}.json").read_text())
        path = "../../final_state.npz" if s in issue12 else "../bf2_frozen.npz"
        assert report["reference_sha256"] == digest(path)
        with np.load(f"paired_{s}.npz", allow_pickle=False) as z:
            v = z["values"]
        d, influence = delta_and_influence(v)
        err = uncertainty(influence)
        np.testing.assert_allclose([d,err], [report["delta"], report["delta_sem"]],
                                   rtol=0, atol=1e-14)
        paired[s] = dict(delta=d, sem=err, influence_rhat=rhat(influence),
                         fraction_rhat=rhat(v[..., 2]), overlap=report["weight_ess_candidate"],
                         swap_acceptance=report.get("swap_acceptance"))
    out[name] = group
out["paired_diagnostics"] = paired
for name, seeds in [("four_standard", initial+confirmation),
                    ("all_six_vs_bf2", initial+confirmation+exchange)]:
    out[name] = aggregate([paired[s]["delta"] for s in seeds],
                          [paired[s]["sem"] for s in seeds])

means, errors, chains = [], [], []
for s in direct:
    stem = "direct" if s == 626152 else f"replica_{s}"
    report = json.loads(Path(stem+".json").read_text())[0]
    with np.load(stem+"_samples.npz", allow_pickle=False) as z:
        e = z["energies"]
    assert e.shape == (40, 768) and np.isfinite(e).all()
    np.testing.assert_allclose([e.mean(), uncertainty(e)], [report["mean"],report["sem"]],
                               rtol=0, atol=1e-14)
    means.append(e.mean())
    errors.append(uncertainty(e))
    chains.append(e)
e = np.concatenate(chains)
out["direct"] = dict(aggregate(means, errors), seeds=direct, samples=e.size,
                     energy_rhat=rhat(e), first_half=e[:,:384].mean(), last_half=e[:,384:].mean())
print(json.dumps(out, indent=2, allow_nan=False))
