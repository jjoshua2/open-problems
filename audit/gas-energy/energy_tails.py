"""Post hoc sensitivity only. Recompute the FCC gain and SE after dropping each chain."""

import json
from pathlib import Path
import numpy as np
from qrec_verify import stats
from energy_report import pair
from read_energy import liquid, CONFIRM


def point(a, b, level=None, orientation=1):
    value, jack = pair(a, b)
    assert orientation in (-1, 1)
    value *= orientation
    jack *= orientation
    w = np.exp(2 * (b[:, :, 1] - a[:, :, 1]))
    w /= w.mean()
    influence = orientation * (
        a[:, :, 0] - a[:, :, 0].mean() - w * (b[:, :, 0] - (w * b[:, :, 0]).mean())
    )
    chain = jack.std() * np.sqrt(len(jack) - 1)
    blocking = stats.sigma_estimates(influence.T)["sigma_blocking"]
    info = stats.blocking(influence.T.ravel())
    if level is None:
        level = info["level"]
    # Upstream discards a prefix for non-powers of two. Keep all 31 chains
    # here and hold the full-run block length fixed for this sensitivity.
    blocks = influence.T.reshape(-1, 2**level).mean(1)
    fixed = blocks.std() / np.sqrt(blocks.size)
    return dict(
        gain=value,
        used=info["n_used"],
        level=info["level"],
        fixed=fixed,
        fixed_z=value / max(chain, fixed),
        fixed_above=value > max(0.03, 3 * chain, 3 * fixed),
        chain=chain,
        blocking=blocking,
        z=value / max(chain, blocking),
        above=value > max(0.03, 3 * chain, 3 * blocking),
    ), influence


def run(seeds=CONFIRM, orientation=1):
    rows, _, _, _ = liquid(seeds)
    main, u = point(*rows, orientation=orientation)
    np.testing.assert_allclose(main["blocking"], main["fixed"], atol=1e-12, rtol=0)
    dropped = [
        point(
            *np.delete(rows, i, axis=2), level=main["level"], orientation=orientation
        )[0]
        for i in range(rows.shape[2])
    ]
    a, b = rows
    w = np.exp(2 * (b[:, :, 1] - a[:, :, 1]))
    va, vb = a[:, :, 0], w * b[:, :, 0]
    deleted = (va.sum() - va) / (va.size - 1) - (vb.sum() - vb) / (w.sum() - w)
    deleted *= orientation
    np.testing.assert_allclose(
        [x["gain"] for x in dropped], orientation * pair(a, b)[1], rtol=0, atol=2e-9
    )
    top = np.argsort(abs(u).ravel())[::-1][:8]
    extremes = []
    for k in top:
        i, j = np.unravel_index(k, u.shape)
        extremes.append(
            dict(
                time=int(i),
                chain=int(j),
                influence=u[i, j] / u.size,
                gain_without=deleted[i, j],
            )
        )
    return dict(
        main=main,
        delete_chains=dropped,
        n_fixed_above=sum(bool(d["fixed_above"]) for d in dropped),
        n_above=sum(bool(d["above"]) for d in dropped),
        hill={str(k): stats.hill_alpha(u, k) for k in [32, 64, 96, 128, 192, 256, 512]},
        square_share={
            str(k): float(np.sort(u.ravel() ** 2)[-k:].sum() / (u * u).sum())
            for k in [1, 8, 32, 128]
        },
        delete_one_span=[deleted.min(), deleted.max()],
        extremes=extremes,
    )


if __name__ == "__main__":
    result = run()
    Path("tails.json").write_text(
        json.dumps(result, indent=2, allow_nan=False, default=lambda z: z.item()) + "\n"
    )
