# SPDX-License-Identifier: Apache-2.0
"""Compare direct estimates and the independent paired contrast. Run in combined-results."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "review"))
from audit_statistics import custom_rank_split_rhat as rhat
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



def read(seed, state):
    if seed in (626152, 904722, 904723):
        name = "direct" if seed == 626152 else f"replica_{seed}"
        path = "../joint-results/" + name
        report = json.loads(Path(path+".json").read_text())[0]
        filename = path+"_samples.npz"
    else:
        path = f"absolute_{seed}"
        report = json.loads(Path(path+".json").read_text())
        assert report["candidate_sha256"] == digest(state)
        assert report["seed"] == seed and report["swap_every"] == 8
        filename = path+".npz"
    with np.load(filename, allow_pickle=False) as z:
        e = z["energies"]
    assert e.shape == ((48, 1024) if 271201 <= seed <= 271204 else (40, 768))
    assert np.isfinite(e).all()
    np.testing.assert_allclose([e.mean(),uncertainty(e)],[report["mean"],report["sem"]],
                               atol=1e-14,rtol=0)
    return e


def summarize(seeds, state):
    # Weight each retained observation equally. Blocks stay inside their own chain.
    runs = [read(s,state) for s in seeds]
    size = np.array([e.size for e in runs])
    weights = size/size.sum()
    means = np.array([e.mean() for e in runs])
    errors = np.array([uncertainty(e) for e in runs])
    mean = weights@means
    propagated = np.linalg.norm(weights*errors)
    # Independent-run cluster sandwich SE with finite-cluster correction.
    scatter = np.linalg.norm(weights*(means-mean))*np.sqrt(len(runs)/(len(runs)-1))
    return dict(seeds=seeds, observations=int(size.sum()), mean=mean,
                propagated_sem=propagated, scatter_sem=scatter, sem=max(scatter,propagated),
                estimates=means.tolist(), errors=errors.tolist(),
                first_half=weights@[x[:,:x.shape[1]//2].mean() for x in runs],
                second_half=weights@[x[:,x.shape[1]//2:].mean() for x in runs],
                rhat=[rhat(e) for e in runs])


def contrast(control, candidate):
    j = summarize(control, "../joint-results/joint.npz")
    c = summarize(candidate, "combined.npz")
    return dict(joint=j, combined=c, delta=c["mean"]-j["mean"], sem=np.hypot(c["sem"],j["sem"]))


old_j = [626152,904722,904723]
old_c = [170816,170817]
new_j = [271201,271202]
new_c = [271203,271204]
paired = json.loads(Path("summary.json").read_text())["joint"]
result = dict(units="Ha/electron", original=contrast(old_j,old_c),
              matched=contrast(new_j,new_c), all_direct=contrast(old_j+new_j,old_c+new_c))
for key in ("original","matched","all_direct"):
    c = result[key]
    c["difference_from_paired_in_se"] = (c["delta"]-paired["delta"])/np.hypot(
        c["sem"],paired["larger_sem"])
print(json.dumps(result,indent=2,allow_nan=False))
