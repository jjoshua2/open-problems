"""Check H102 layout, then test serialized symbolic-batch JAX on trusted inputs."""

import argparse
import json
from math import comb
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np
from jax import export
from qrec_verify import external


def validate_layout(folder, x):
    with np.load(folder / "amplitudes.npz", allow_pickle=False) as f:
        table, lane, values = f["lookup"], f["lane"], f["values"]
    if values.dtype != np.float64 or values.ndim != 1 or not np.isfinite(values).all():
        raise ValueError("Coefficient dtype or values")
    dn, dz = [a // 2 for a in table.shape[1:3]]
    center = (dn, dz)
    if (
        table.shape != (102, 2 * dn + 1, 2 * dz + 1, 4, 3)
        or table.dtype != np.int32
        or (table < 0).any()
    ):
        raise ValueError("Wrong metadata")
    width = int(table[..., 1:].max())
    if (
        width < 2
        or lane.dtype != np.int32
        or not np.array_equal(lane, np.arange(width))
    ):
        raise ValueError("Lane indices disagree with block width")
    sizes = table[..., 1].astype(np.int64) * table[..., 2]
    if np.any(table[sizes == 0]):
        raise ValueError("Malformed missing sector")
    off = table[..., 0][sizes > 0]
    order = np.argsort(off)
    spans = sizes[sizes > 0][order]
    np.testing.assert_array_equal(np.cumsum(spans), off[order] + spans)
    if spans.sum() != len(values):
        raise ValueError("Inconsistent spans")
    # Count structurally allowed strings independently of internal multiplicity.
    frontier = {center: (1, 1)}
    for site in table:
        step = {}
        for (i, j), (count, dim) in frontier.items():
            if i not in range(2 * dn + 1) or j not in range(2 * dz + 1):
                raise ValueError("Sector outside lookup")
            for label, (a, b) in enumerate(((-1, 0), (0, 1), (0, -1), (1, 0))):
                _, nr, nc = site[i, j, label]
                if not nr:
                    continue
                prev, right = step.get((i + a, j + b), (0, nc))
                if nr != dim or nc != right:
                    raise ValueError("Inconsistent sector dimensions")
                step[i + a, j + b] = (prev + count, nc)
        frontier = step
    if set(frontier) != {center} or frontier[center][1] != 1:
        raise ValueError("Final charge sector")
    # Verify the last five rows hit both endpoints and the actual maximum width.
    down, up = np.split(x[-5:], 2, axis=1)

    def before(v):
        return v.cumsum(axis=1) - v

    q, z = before(down + up - 1), before(up - down)
    _, charge, spin, _ = np.nonzero(sizes)
    charge, spin = charge - dn, spin - dz
    extrema = charge.max(), charge.min(), spin.max(), spin.min()
    if (q[0].max(), q[1].min(), z[2].max(), z[3].min()) != extrema:
        raise ValueError("Missing boundary probe")
    path = table[np.arange(102), q[4] + dn, z[4] + dz, up[4] + 2 * down[4]]
    if path[:, 1:].max() != width:
        raise ValueError("Missing width probe")
    return {
        "blocks": len(off),
        "coefficients": len(values),
        "max_charge": dn,
        "max_twosz": dz,
        "width": width,
        "supported_paths": frontier[center][0],
        "total_strings": comb(102, 51) ** 2,
    }


def audit(folder, instance):
    with np.load(folder / "support_check.npz", allow_pickle=False) as f:
        x, ref = f["x"], f["logpsi"]
    if x.shape != (3077, 204) or ref.shape != (len(x),):
        raise ValueError("Unexpected reference rows")
    if (
        not np.isin(x, [0, 1]).all()
        or not (x.reshape(-1, 2, 102).sum(axis=2) == 51).all()
    ):
        raise ValueError("Unbalanced test configurations")
    if not ((x[512:1024] != x[:512]).sum(axis=1) == 2).all():
        raise ValueError("Null or multistep hop")
    result = {"layout": validate_layout(folder, x)}
    path = Path(__file__).with_name("state_exact.py")
    state = external._load_jax(
        str(path) + ":build", str(folder / "amplitudes.npz"), instance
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
    padded = np.pad(x, ((0, -len(x) % 32), (0, 0)), mode="edge")
    chunks = [padded[i : i + 32] for i in range(0, len(padded), 32)]
    got = np.concatenate(
        [np.asarray(compiled(params, chunk.astype(np.float64))) for chunk in chunks]
    )[: len(x)]
    with np.load(folder / "finite_check.npz", allow_pickle=False) as finite:
        finite_rows = np.isfinite(ref.real)
        np.testing.assert_array_equal(finite["x"], x[finite_rows])
        np.testing.assert_array_equal(finite["logpsi"], ref[finite_rows])
    for name, lo, hi in (
        ("born", 0, 512),
        ("hop", 512, 1024),
        ("uniform", 1024, 3072),
        ("boundaries", 3072, 3077),
    ):
        a, b = ref[lo:hi], got[lo:hi]
        nz = np.isfinite(a.real)
        np.testing.assert_array_equal(~nz, np.isneginf(b.real))
        np.testing.assert_array_equal(a.imag > 0, b.imag > 0)
        np.testing.assert_array_equal(np.isfinite(b.real), nz)
        if name == "boundaries" and not nz.all():
            raise ValueError("Vanishing boundary amplitude")
        err = float(np.max(np.abs(np.expm1(a[nz] - b[nz]))))
        if not err <= 1e-9 or not np.all(np.isfinite(b.imag)):
            raise ValueError((name, err))
        result[name] = {
            "rows": hi - lo,
            "nonzero": int(nz.sum()),
            "negative": int((b.imag > 0).sum()),
            "max_relative_error": err,
        }
    state.close()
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
