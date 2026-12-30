"""Compare fixed proposal schedules by initial configuration, without selecting starts."""

import json
from pathlib import Path
import numpy as np
from scipy.stats import binomtest
from frozen import base
from report_warm import difference


def matched(a, b):
    u = int(np.sum(a & ~b))
    v = int(np.sum(~a & b))
    return dict(
        drift=int(a.sum()),
        mixed=int(b.sum()),
        both=int((a & b).sum()),
        drift_only=u,
        mixed_only=v,
        exact_p=binomtest(u, u + v, 0.5).pvalue if u + v else 1.0,
        delta=difference(a.astype(float) - b),
    )


def histories():
    out = []
    for seed, f in [
        (1363002, "gas-transfer/fcc/test.npz"),
        (1363003, "gas-refit/fcc/reverse.npz"),
        (1363011, "gas-order/fcc/fresh.npz"),
    ]:
        src = np.load(base.parent / f)
        v = src["parent"] if "parent" in src else src["rows"][0]
        h = np.load("history-" + str(seed) + ".npz")
        assert int(h["seed"]) == seed
        z = h["logs"]
        np.testing.assert_allclose(z[-1], v[0, :, 1], atol=1e-7, rtol=0)
        assert z.shape == (23, v.shape[1])
        stale = h["stale"]
        cases = []
        for i in np.where((z[20] < -200) | (z[22] < -200))[0]:
            cases.append(
                dict(
                    chain=int(i),
                    warm_no_motion=int(stale[:20, i].sum()),
                    fixed_through_210=bool(stale[:21, i].all()),
                    log=z[[0, 20, 21, 22], i].tolist(),
                    retained_log=v[:6, i, 1].tolist(),
                    energy=v[:6, i, 0].tolist(),
                )
            )
        out.append(
            dict(
                seed=seed,
                n=v.shape[1],
                cases=cases,
                extra_low_after_step_4=int((v[4:, :, 1] < -200).sum()),
                seconds=float(h["seconds"]),
            )
        )
    return out


def run():
    v = dict(np.load("mixed.npz"))
    assert int(v["seed"]) == 1363031 and v["logs"].shape == (2, 23, 128)
    assert (
        str(v["binary"]) == json.loads((base / "fcc/probe.json").read_text())["binary"]
    )
    assert np.isfinite(v["logs"]).all() and np.isfinite(v["rows"]).all()
    np.testing.assert_array_equal(v["logs"][0, 0], v["logs"][1, 0])
    for t in v["taus"]:
        np.testing.assert_array_equal(t, np.load(base / "fcc/fresh.npz")["warm"][:, 0])
    low = v["logs"] < -200
    e = v["rows"][:, :, 0]
    out = dict(
        history=histories(),
        seconds=v["seconds"].tolist(),
        low_counts=low.sum(2).tolist(),
        medians=np.median(v["logs"], axis=2).tolist(),
        no_motion=matched(*v["stale"][:, :20].all(1)),
        after200=matched(*low[:, 20]),
        after220=matched(*low[:, 22]),
        first_energy=dict(
            mean=e.mean(1).tolist(),
            sd=e.std(1, ddof=1).tolist(),
            min=e.min(1).tolist(),
            max=e.max(1).tolist(),
            delta=difference(e[0] - e[1]),
        ),
        first_extreme=matched(*(abs(e + 22654.98) > 500)),
    )
    endpoint = out["after200"]
    out["gate"] = bool(
        endpoint["drift"] > endpoint["mixed"] and endpoint["exact_p"] < 0.01
    )
    return out


if __name__ == "__main__":
    z = run()
    print(z["after200"], z["after220"], z["gate"])
    Path("mixed.json").write_text(json.dumps(z, indent=2, allow_nan=False) + "\n")
