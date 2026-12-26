"""Independently re-evaluate both 64-draw windows from the #344 profile.

This keeps the original samples, including outliers. A new local energy does
not validate the transition probabilities of the sampler that produced them.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

import recheck
from spin_sensitivity import REV, SUM_REV


def selected_rows(root, row):
    windows = []
    for name, burn in (("short", 16), ("", 4096)):
        d = root / name
        plan = json.loads((d / "plan.json").read_text())
        expected = dict(pr=344, chains=16, keep=512, sweeps=burn, first_seed=82410344,
                        second_seed=82410345, diagnostic_only=True, checkpoint=row["weights_sha256"],
                        state=row["state_sha256"], instance=row["instance_sha256"],
                        sampler=REV, sum_revision=SUM_REV)
        if any(plan[k] != v for k, v in expected.items()):
            raise ValueError("Expected the 16-chain #344 follow-up")
        x, e = [], []
        for n in (0, 1):
            with np.load(d / f"b{n}.npz", allow_pickle=False) as z:
                states = z["x"]
                if (states.shape != (8, 512, 128) or not np.isin(states, (-1, 1)).all()
                        or states.sum(axis=2).any() or z["eloc"].shape != (8, 512)
                        or not np.isfinite(z["eloc"]).all()):
                    raise ValueError("Unexpected spin draws")
                x.append(states[:, :64].astype(np.int8))
                e.append(z["eloc"][:, :64])
        windows.append((np.concatenate(x), np.concatenate(e), plan))
    if dict(windows[0][2], sweeps=4096) != windows[1][2]:
        raise ValueError("Expected identical sampler and library for both windows")
    return windows


def local_energy(system, evaluate, samples):
    """Same per-row operator sum as generic_local_energy. Skip only zero matrix elements."""
    connected, matrix = system.hamiltonian.get_conn_padded(samples)
    connected, matrix = np.asarray(connected), np.asarray(matrix)
    if (matrix.ndim != 2 or matrix.shape[0] != len(samples)
            or connected.shape != matrix.shape + samples.shape[1:]):
        raise ValueError("Misaligned connections")
    mask = matrix != 0
    if not np.isfinite(matrix).all() or not mask.any(axis=1).all():
        raise ValueError("Invalid connected matrix")
    x = np.concatenate([samples, connected[mask]])
    logs = np.asarray(evaluate(x))
    if logs.shape != (len(x),) or not np.isfinite(logs).all():
        raise ValueError("Invalid log amplitudes")
    e = np.zeros(matrix.shape, complex)
    parents = np.nonzero(mask)[0]
    e[mask] = matrix[mask] * np.exp(logs[len(samples):] - logs[parents])
    total = e.sum(axis=1)
    if not np.isfinite(total).all():
        raise ValueError("Invalid local energy")
    return total


def restore(results, inverse, shape):
    """A repeated state has the same energy but still counts as a separate draw."""
    values = np.asarray(results)
    order = np.asarray(inverse).ravel()
    if (values.ndim != 1 or not np.isfinite(values).all()
            or order.dtype.kind not in "iu" or len(order) != np.prod(shape)
            or not np.array_equal(np.unique(order), np.arange(len(values)))):
        raise ValueError("Missing or invalid spin values")
    return values[order].reshape(shape)


def compare(series, baseline):
    # Pauli totals -> spin-dot-spin energy per site.
    if series.shape != (2, 16, 64) or series.shape != baseline.shape:
        raise ValueError("Both full 64-draw windows are required")
    if not np.isfinite(series).all() or not np.isfinite(baseline).all():
        raise ValueError("Non-finite series")
    shift = (series[0] - series[1]).mean(axis=1) / 512
    diffs = abs(series - baseline)
    problems = ~np.isclose(baseline, series, rtol=1e-7, atol=1e-7)
    return dict(energies_per_site=(series.mean(axis=(1, 2)) / 512).tolist(),
                chain_differences=shift.tolist(), short_minus_long=float(shift.mean()),
                paired_se=float(shift.std(ddof=1)/4),
                max_abs_per_site=(diffs.max(axis=(1, 2))/512).tolist(),
                mean_replay_minus_original_per_site=((series-baseline).mean(axis=(1, 2))/512).tolist(),
                n_outside_tolerance=problems.sum(axis=(1, 2)).tolist(),
                outside=[dict(burn=(16, 4096)[int(w)], chain=int(i), draw=int(j),
                              original_total=float(baseline[w,i,j]), replay_total=float(series[w,i,j]))
                         for w,i,j in np.argwhere(problems)])


def run(root, cache, out):
    row = recheck.checkpoint(344)
    windows = selected_rows(root, row)
    args = recheck.inputs(row, (cache / "344" / row["weights_sha256"]).resolve())
    inst = json.loads(Path(args[1]).read_text())
    sys.path.insert(0, str(recheck.ROOT))
    import verify
    revision = verify.bundle_revision()
    sys.path.insert(0, str(verify.BUNDLE))
    import jax
    import jax.numpy as jnp
    jax.config.update("jax_enable_x64", True)
    from qrec_verify import external, hamiltonians, score
    system = hamiltonians.build(inst)
    x = np.stack([w[0] for w in windows])
    raw = np.stack([w[1] for w in windows])
    plan = dict(pr=344, diagnostic_only=True, claim_ready=False, verifier=revision,
                plans=[w[2] for w in windows], counts=[1024,1024],
                spins_sha256=hashlib.sha256(x.tobytes()).hexdigest(),
                original_sha256=hashlib.sha256(raw.tobytes()).hexdigest())
    out.mkdir(parents=True, exist_ok=False)
    (out / "plan.json").write_text(json.dumps(plan, indent=2)+"\n")
    state = external.load_state(args[3], args[5], inst, read_only=[str(out)])
    try:
        def evaluate(configs):
            arrays = []
            for i in range(0, len(configs), 64):
                batch = configs[i:i+64]
                if len(batch) < 64:
                    batch = np.concatenate([batch, np.repeat(batch[:1], 64-len(batch), axis=0)])
                arrays.append(np.asarray(state.model.apply(state.variables, jnp.asarray(batch))))
            return np.concatenate(arrays)[:len(configs)]

        # Both known discrepancies are the first retained draw of a chain.
        selected = [(0,5,0), (0,13,0), (0,0,63), (1,0,0), (1,15,63)]
        check = np.stack([x[t] for t in selected])
        full = score.generic_local_energy(system, state.model, state.variables, check, 64)
        sparse = local_energy(system, evaluate, check)
        np.testing.assert_allclose(sparse, full, rtol=1e-10, atol=1e-10, equal_nan=False)
        controls = [dict(index=i, original_total=float(raw[i]), generic_total=float(a.real),
                         sparse_total=float(b.real)) for i,a,b in zip(selected, full, sparse)]
        (out / "controls.json").write_text(json.dumps(controls, indent=2, allow_nan=False)+"\n")
        print(controls, flush=True)
        # Evaluate each distinct spin pattern once and restore all multiplicities.
        distinct, inverse = np.unique(x.reshape(-1,128), axis=0, return_inverse=True)
        results = []
        for i in range(0, len(distinct), 8):
            values = local_energy(system, evaluate, distinct[i:i+8])
            if not np.isfinite(values).all() or np.max(abs(values.imag)) > 1e-7:
                raise ValueError("Invalid local energy")
            results.extend(values.real)
            if len(results) % 64 == 0 or len(results) == len(distinct):
                print(len(results), len(distinct), flush=True)
                np.save(out / "partial.npy", np.asarray(results))
        series = restore(results, inverse, raw.shape)
        np.testing.assert_allclose([series[i] for i in selected], full.real,
                                   rtol=1e-10, atol=1e-10, equal_nan=False)
    finally:
        state.close()
    report = dict(plan=plan, controls=controls, distinct=len(distinct),
                  replay_sha256=hashlib.sha256(series.tobytes()).hexdigest(),
                  **compare(series, raw))
    np.save(out / "series.npy", series)
    (out / "diagnostic.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(report["short_minus_long"], report["paired_se"], report["n_outside_tolerance"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("profile", type=Path)
    p.add_argument("--dir", required=True, type=Path)
    p.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "qmbl-rechecks")
    a = p.parse_args()
    run(a.profile.resolve(), a.cache, a.dir.resolve())
