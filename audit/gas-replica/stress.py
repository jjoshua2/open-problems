"""Select stress positions, then independently check packaged signs and values."""

import hashlib
import json
from pathlib import Path
import sys
import numpy as np


def coordinates(key):
    x = np.load(key + "-positions.npy")
    assert hashlib.sha256(x.tobytes()).hexdigest() == str(
        np.load(key + ".npz")["positions"]
    )
    return x


def select_bcc():
    from parent_report import loadbank, controls, blocks, seeds
    from frozen import terms

    r, s, ql, _ = loadbank()
    cal = controls()
    _, inf, z = terms(*r, s, -1, cal["scale"])
    adj = inf - cal["coefficients"]["hermitian"] * z["hermitian"]
    order = ql[3::4, :, 0]
    idx = np.unique([abs(v - v.mean()).argmax() for v in [inf, adj, order]])
    X = np.concatenate(
        [
            np.concatenate([coordinates(f"{seed}-{first:04d}") for first in blocks])
            for seed in seeds
        ],
        axis=1,
    )
    X = X[:, np.r_[0:16, 32:48, 16:32, 48:64]]
    np.savez_compressed("extreme.npz", index=idx, x=X.reshape(-1, 192)[idx])


def select_fcc():
    from ratio_report import data, signed

    _, f, *_ = data()
    r = signed(f)
    X = np.concatenate(
        [coordinates(f"ratio-{first:03d}") for first in range(0, 160, 40)], axis=1
    )
    ix = abs(r - 1).reshape(2, -1).argmax(1)
    np.savez_compressed(
        "extreme.npz", index=ix, x=X.reshape(2, -1, 408)[np.arange(2), ix]
    )


def validate_fcc(x, ix, family="fcc"):
    import jax
    import state
    from states30 import load
    from engine import Engine
    from ratio_report import data, signed
    from exchange import accept

    jax.config.update("jax_enable_x64", True)
    if family == "long":
        from long_report import data as long_data

        f = long_data()[1][128:]
        expected = f.reshape(-1, 4)[ix]
        j = np.array([abs(v - 1).argmax() for v in np.split(signed(f), 2, axis=1)])
        np.testing.assert_array_equal(ix, j // 4 * 8 + j % 4 + np.array([0, 4]))
    else:
        if family == "trajectory":
            from trajectory_report import data as trajectory_data

            _, f, *_ = trajectory_data()
        else:
            _, f, *_ = data()
        expected = f.reshape(2, -1, 4)[np.arange(2), ix]
        np.testing.assert_array_equal(ix, abs(signed(f) - 1).reshape(2, -1).argmax(1))
    ex = np.load("exchange-examples.npz")
    *_, old, new, logu, out = ex["draw"].T
    assert sorted(out) == [0, 1]
    y = np.concatenate([x, ex["before"], ex["after"]])
    I, m = load(30)
    apply = jax.jit(state.build(I))
    errors = {}
    fields = []
    for j, (name, p) in enumerate(
        [("parent", m["parent"]), ("robust", dict(np.load("robust.npz")))]
    ):
        e = Engine(I, p, "double")
        z, s, *_ = e.run(p, y)
        np.testing.assert_allclose(z[:2], expected[:, 2 * j], atol=1e-7, rtol=0)
        np.testing.assert_array_equal(s[:2], expected[:, 2 * j + 1])
        sign, l = np.array([np.asarray(apply(p, t[None])).ravel() for t in y]).T
        np.testing.assert_array_equal(sign, s)
        np.testing.assert_allclose(l, z, atol=1e-6, rtol=0)
        errors[name] = abs(l - z).tolist()
        fields.append(l)
        if j == 0:
            np.testing.assert_allclose(l[2:], np.r_[old, new], atol=1e-6, rtol=0)
            np.testing.assert_array_equal(accept(l[2:4], l[4:], logu), out)
            margin = abs(logu - 2 * (l[4:] - l[2:4]))
    diff = abs((fields[1] - fields[0])[:2] - (expected[:, 2] - expected[:, 0]))
    assert diff.max() < 1e-6
    report = dict(
        passed=True,
        jax=jax.__version__,
        log_errors=errors,
        log_ratio_errors=diff.tolist(),
        decision_margins=margin.tolist(),
    )
    Path(family + "-stress.json" if family != "fcc" else "stress.json").write_text(
        json.dumps(report, allow_nan=False, indent=2) + "\n"
    )


if __name__ == "__main__":
    family = sys.argv[1]
    assert family in ["bcc", "fcc", "trajectory", "long"]
    if "--select" in sys.argv:
        assert family in ("bcc", "fcc")
        (select_bcc if family == "bcc" else select_fcc)()
    a = np.load(
        family + "-extreme.npz" if family in ("trajectory", "long") else "extreme.npz"
    )
    if family == "bcc":
        from validate30 import check

        check(100, ["parent", "joint"], positions=a["x"], output="stress.json")
    else:
        validate_fcc(a["x"], a["index"], family)
