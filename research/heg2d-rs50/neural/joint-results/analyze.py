# SPDX-License-Identifier: Apache-2.0
"""Rebuild equal-seed estimates from raw arrays. Run in the results directory."""
import hashlib
import json
from pathlib import Path
import numpy as np


def analyze(kind, seeds, checkpoint=None):
    is_joint = kind == "joint"
    state = Path(checkpoint or (kind + ".npz"))
    digest = hashlib.sha256(state.read_bytes()).hexdigest()
    prefix = "paired_" if is_joint else "angle_"
    rng = np.random.default_rng(327921)
    data = {}
    for seed in seeds:
        path = prefix + str(seed)
        report = json.loads(Path(path + ".json").read_text())
        with np.load(path + ".npz", allow_pickle=False) as z:
            values = z["values"]
            assert np.isfinite(values).all() and values.shape[:2] == (32, 512)
            np.testing.assert_allclose(z["acceptance"].mean(), report["acceptance"])
        assert report["seed"] == seed
        base, new, f = values[:, :, :3].transpose(2, 0, 1)
        if is_joint:
            assert digest == report["candidate_sha256"]
            assert np.all((f >= 0) & (f <= 1))
            w0, w1 = f, 1-f
            methods = [("local", new, report["delta"], report["delta_sem"])]
        else:
            assert np.all(f > 0)
            w0, w1 = np.ones_like(f), f
            methods = [(k, e, report[k]["delta"], report[k]["sem"])
                       for k, e in [("local", new), ("integration_by_parts", values[..., 3])]]
        # Resample whole chains, sharing indices across estimators of the same seed.
        idx = rng.integers(0, len(base), (20000, len(base)))
        for key, candidate, expected, sem in methods:
            def delta(s):
                return np.average(candidate[s], weights=w1[s])-np.average(base[s], weights=w0[s])

            def resample(e, w):
                return (e*w).sum(1)[idx].sum(1)/w.sum(1)[idx].sum(1)

            d = delta(np.s_[:, :])
            np.testing.assert_allclose(d, expected, atol=1e-14, rtol=0)
            bootstrap = resample(candidate, w1)-resample(base, w0)
            data.setdefault(key, []).append((d, sem, bootstrap, delta(np.s_[:, :256]),
                                             delta(np.s_[:, 256:])))
    out = {"candidate_sha256": digest, "seeds": seeds, "unit": "Ha/electron"}
    for key, rows in data.items():
        d, sem, boot, first, last = [np.array(col) for col in zip(*rows)]
        combined = np.linalg.norm(sem)/2
        out[key] = dict(per_seed=d.tolist(), per_seed_sem=sem.tolist(), delta=d.mean(),
                        sem=combined, first_half=first.mean(), second_half=last.mean(),
                        chain_bootstrap_95=np.quantile(boot.mean(0), [.025, .975]).tolist(),
                        seed_difference_in_se=abs(d[0]-d[1])/(2*combined))
    if not is_joint:
        # Both estimates use identical configurations, so compare them as paired data.
        dif = np.mean([x[2]-y[2] for x, y in zip(data["local"], data["integration_by_parts"])], 0)
        out["local_minus_ibp_bootstrap_95"] = np.quantile(dif, [.025, .975]).tolist()
    return out


if __name__ == "__main__":
    if Path("joint.npz").is_file():
        result = analyze("joint", [371142, 486819])
    else:
        result = analyze("angular", [609183, 327048])
    print(json.dumps(result, indent=2, allow_nan=False))
