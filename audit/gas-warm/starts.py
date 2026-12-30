"""Exploratory shared-start checks. These do not alter the predeclared rates."""

import json
from pathlib import Path
import numpy as np
from frozen import terms
from controls import plan
from qrec_verify import stats


def compare(a):
    x, y = a.mean(1)

    def corr(x, y):
        return float(np.corrcoef(x, y)[0, 1])

    def diag(z):
        return dict(
            rhat=stats.rhat(z.T)["rhat"],
            iat=stats.ess(z.T)["iat"],
            within_half_corr=corr(*[u.mean(0) for u in np.split(z, 2, axis=0)]),
        )

    return dict(
        paired_correlation=corr(x, y),
        means=[x.tolist(), y.tolist()],
        short=diag(a[0]),
        long=diag(a[1]),
    )


def events(rows, cal):
    v = []
    for r in rows.transpose(1, 0, 2, 3, 4):
        _, impact, _ = terms(
            *r[:, :, :, [0, 1, 3, 4]], r[0, :, :, 2] * r[1, :, :, 2], -1, cal["scale"]
        )
        v.append(impact)
    return np.asarray(v)


def run():
    d = dict(np.load("paired.npz"))
    cal = plan("fcc")
    rows = d["rows"]
    a = rows[0, :, :, :, 0]
    impact = events(rows, cal)
    hit = abs(impact) > cal["influence_p95"]
    energy = abs(a - cal["energy_center"]) > cal["energy_p95"]
    top = int(np.argmax(hit.sum((0, 1))))
    omit = events(np.delete(rows, top, axis=3), cal)
    p = rows[0]
    q = rows[1]
    ratio = (
        np.exp(q[:, :, :, 1] - p[:, :, :, 1])
        * p[:, :, :, 2]
        * q[:, :, :, 2]
        / cal["scale"]
    )
    return dict(
        top=top,
        influence=compare(hit.astype(float)),
        without_top=compare((abs(omit) > cal["influence_p95"]).astype(float)),
        counts=hit.sum(1).tolist(),
        abs_influence=compare(abs(impact)),
        energy=compare(energy.astype(float)),
        ratio=compare(ratio),
        abs_ratio_change=compare(abs(ratio - 1)),
        log=compare(p[:, :, :, 1]),
        cancellation=compare(d["condition"].max(0)),
        log_range=p[:, :, top, 1].min(axis=1).tolist(),
        parent_sign_flips=(np.diff(p[:, :, :, 2], axis=1) != 0).sum(1).tolist(),
    )


if __name__ == "__main__":
    v = run()
    for k, x in v.items():
        if isinstance(x, dict):
            print(
                k,
                *[
                    round(y, 4)
                    for y in [
                        x["paired_correlation"],
                        x["short"]["rhat"],
                        x["long"]["rhat"],
                    ]
                ],
            )
    Path("starts.json").write_text(json.dumps(v, allow_nan=False, indent=2) + "\n")
