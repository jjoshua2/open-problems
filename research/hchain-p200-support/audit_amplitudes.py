"""Exercise the bundled verifier's JAX adapter and serialized handoff on trusted files."""

import argparse
import json
from math import atan2, comb, exp, log
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np
from jax import export
from qrec_verify import external


def validate_layout(folder):
    # Exact path count in the serialized table. Count occupation strings,
    # independent of the number of internal block indices on a path.
    with np.load(folder / "amplitudes.npz", allow_pickle=False) as f:
        table = f["lookup"]
        values = f["values"]
    if values.dtype != np.float64 or not np.isfinite(values).all():
        raise ValueError("Coefficient dtype or values")
    if table.shape != (102, 9, 9, 4, 3) or table.dtype != np.int32:
        raise ValueError("Wrong metadata")
    sizes = table[..., 1] * table[..., 2]
    off = table[..., 0][sizes > 0]
    order = np.argsort(off)
    spans = sizes[sizes > 0][order]
    np.testing.assert_array_equal(np.cumsum(spans), off[order] + spans)
    if spans.sum() != len(values) or table[..., 1:].max() > 62:
        raise ValueError("Inconsistent spans")
    frontier = {(4, 4): (1, 1)}
    for site in table:
        step = {}
        for (i, j), (count, dim) in frontier.items():
            if i not in range(9) or j not in range(9):
                continue
            for label, (a, b) in enumerate(((-1, 0), (0, 1), (0, -1), (1, 0))):
                _, nr, nc = site[i, j, label]
                if not nr:
                    continue
                prev, right = step.get((i + a, j + b), (0, nc))
                if nr != dim or nc != right:
                    raise ValueError("Inconsistent sector dimensions")
                step[i + a, j + b] = (prev + count, nc)
        frontier = step
    if set(frontier) != {(4, 4)} or frontier[4, 4][1] != 1:
        raise ValueError("Final charge sector")
    return dict(
        blocks=len(off),
        coefficients=len(values),
        supported_paths=frontier[4, 4][0],
        total_strings=comb(102, 51) ** 2,
    )


def evaluate(folder, instance, adapter, x):
    path = Path(__file__).with_name("state.py")
    state = external._load_jax(
        str(path) + ":" + adapter, str(folder / "amplitudes.npz"), instance
    )
    params = state.variables

    def fn(v, x):
        return state.model.apply(v, x.astype(jnp.int8))

    ps = jax.tree_util.tree_map(
        lambda a: jax.ShapeDtypeStruct(a.shape, a.dtype), params
    )
    (b,) = export.symbolic_shape("b")
    data = export.export(jax.jit(fn))(
        ps, jax.ShapeDtypeStruct((b, 204), jnp.float64)
    ).serialize(vjp_order=0)
    compiled = jax.jit(export.deserialize(data).call)
    chunks = [x[i : i + 32] for i in range(0, len(x), 32)]
    got = np.concatenate(
        [np.asarray(compiled(params, chunk.astype(np.float64))) for chunk in chunks]
    )
    state.close()
    return got


def reference(row, original):
    dn, up = np.split(row.astype(int), 2)
    singles = np.flatnonzero(up + dn == 1)
    k = int(sum(dn[singles[::2]]))
    m = len(singles) // 2
    # Explicit permutation to down-first creation order.
    occupied = [i for a in range(102) for i in (a + 102, a) if row[i]]
    crossings = sum(a > b for i, a in enumerate(occupied) for b in occupied[i + 1 :])
    cost = sum(int(sum((up + dn - 1)[:i])) ** 2 for i in range(102))
    mag = exp(-128 * cost / (1024 + cost)) * 2**-250 / comb(m, k)
    z = complex(
        (-1 if original.imag else 1) * exp(original.real), (-1) ** (crossings + k) * mag
    )
    return log(abs(z)) + 1j * atan2(z.imag, z.real)


def audit(folder, instance):
    result = {"layout": validate_layout(folder)}
    with np.load(folder / "support_check.npz", allow_pickle=False) as f:
        x, ref = f["x"], f["logpsi"]
    if x.shape != (3072, 204) or ref.shape != (len(x),):
        raise ValueError("unexpected reference rows")
    got = evaluate(folder, instance, "build", x)
    with np.load(folder / "finite_check.npz", allow_pickle=False) as finite:
        finite_rows = np.isfinite(ref.real)
        np.testing.assert_array_equal(finite["x"], x[finite_rows])
        np.testing.assert_array_equal(finite["logpsi"], ref[finite_rows])
    for name, lo, hi in (("born", 0, 512), ("hop", 512, 1024), ("uniform", 1024, 3072)):
        a, b = ref[lo:hi], got[lo:hi]
        nz = np.isfinite(a.real)
        np.testing.assert_array_equal(~nz, np.isneginf(b.real))
        np.testing.assert_array_equal(a.imag > 0, b.imag > 0)
        np.testing.assert_array_equal(np.isfinite(b.real), nz)
        err = float(np.max(np.abs(np.expm1(a[nz] - b[nz]))))
        if not err <= 1e-9 or not np.all(np.isfinite(b.imag)):
            raise ValueError((name, err))
        result[name] = dict(
            rows=hi - lo,
            nonzero=int(nz.sum()),
            negative=int((b.imag > 0).sum()),
            max_relative_error=err,
        )
    # Worst prefix excursion, largest spin binomial, and their complements.
    half = np.arange(102) < 51
    extreme = np.stack(
        [np.r_[half, half], np.r_[~half, ~half], np.r_[half, ~half], np.r_[~half, half]]
    )
    trial = np.concatenate([x, extreme])
    original = np.r_[ref, evaluate(folder, instance, "build", extreme)]
    expected = np.array(
        [reference(row, v) for row, v in zip(trial, original, strict=True)]
    )
    out = evaluate(folder, instance, "build_bridge", trial)
    relerr = float(np.max(np.abs(np.expm1(expected - out))))
    if not relerr < 1e-9 or not np.isfinite(out).all() or out.real.min() < -337:
        raise ValueError(("bridge", relerr))
    result["bridge"] = dict(
        rows=len(out),
        finite=int(np.isfinite(out).sum()),
        max_relative_error=relerr,
        min_logabs=float(out.real.min()),
    )
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("instance", type=Path)
    args = p.parse_args()
    jax.config.update("jax_enable_x64", True)
    print(
        json.dumps(audit(args.folder, json.loads(args.instance.read_text())), indent=2)
    )
