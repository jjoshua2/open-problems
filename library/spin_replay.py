"""Independently re-evaluate both 64-draw windows from the #344 profile.

This keeps the original samples, including outliers. A new local energy does
not validate the transition probabilities of the sampler that produced them.
"""
import argparse
import csv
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


def read_window(path):
    """Unpack 128 spins, site zero in the most significant bit of the first byte."""
    x = np.empty((16, 64, 128), dtype=np.int8)
    raw, replay = np.empty((2, 16, 64), dtype=np.float64)
    with path.open(newline="") as f:
        records = list(csv.DictReader(f))
    if len(records) != raw.size:
        raise ValueError("Incomplete 16-chain window")
    for (i, j), rec in zip(np.ndindex(raw.shape), records):
        if (int(rec["chain"]), int(rec["draw"])) != (i, j):
            raise ValueError("Missing or out-of-order draw")
        packed = np.frombuffer(bytes.fromhex(rec["up_bits_hex"]), dtype=np.uint8)
        if len(packed) != 16:
            raise ValueError("Expected 128 spin bits")
        x[i, j] = 2*np.unpackbits(packed, bitorder="big").astype(np.int8)-1
        raw[i, j] = float(rec["sampler_total"])
        replay[i, j] = float(rec["replay_total"])
    if x.sum(-1).any():
        raise ValueError("Wrong spin sector")
    return x, raw, replay


def saved_windows(directory, row):
    """Check the archive before using its numbers or re-evaluating the saved positions."""
    report = json.loads((directory / "344-replay.json").read_text())
    plan = report["plan"]
    windows = [read_window(directory / f"344-window-{burn}.csv") for burn in (16, 4096)]
    x, raw, series = (np.stack(a) for a in zip(*windows))
    if (plan["pr"] != 344 or not plan["diagnostic_only"] or plan["claim_ready"]
            or [a["sweeps"] for a in plan["plans"]] != [16, 4096]
            or any(a["checkpoint"] != row["weights_sha256"] or a["state"] != row["state_sha256"]
                   or a["instance"] != row["instance_sha256"] for a in plan["plans"])
            or hashlib.sha256(x.tobytes()).hexdigest() != plan["spins_sha256"]
            or hashlib.sha256(raw.astype("<f8").tobytes()).hexdigest() != plan["original_sha256"]
            or hashlib.sha256(series.astype("<f8").tobytes()).hexdigest() != report["replay_sha256"]):
        raise ValueError("Unexpected #344 plan or data digest")
    checks = compare(series, raw)
    if (checks["outside"] != report["outside"]
            or checks["n_outside_tolerance"] != report["n_outside_tolerance"]
            or len(np.unique(x.reshape(-1, 128), axis=0)) != report["distinct"]):
        raise ValueError("Incorrect mismatch inventory")
    for field in ("energies_per_site", "chain_differences", "short_minus_long", "paired_se",
                  "max_abs_per_site", "mean_replay_minus_original_per_site"):
        np.testing.assert_allclose(checks[field], report[field], atol=1e-14, rtol=1e-12, equal_nan=False)
    return list(zip(x, raw, plan["plans"])), series


def summarize(series):
    """Post hoc contrasts from the fixed 16-chain diagnostic, with no draws removed."""
    if series.shape != (2, 16, 64) or not np.isfinite(series).all():
        raise ValueError("Expected all #344 local energies")
    shifts = (series[0] - series[1]) / 512
    means = shifts.mean(axis=1)
    leave_one_out = (means.sum()-means)/(len(means)-1)
    windows = []
    for start, end in ((0, 32), (32, 64), (0, 64)):
        values = shifts[:, start:end].mean(axis=1)
        windows.append(dict(first=start, last=end-1, mean=float(values.mean()),
                            paired_se=float(values.std(ddof=1)/np.sqrt(len(values))),
                            positive=int((values > 0).sum())))
    return dict(pr=344, diagnostic_only=True, claim_ready=False, paired_windows=windows,
                min_without_one_chain=float(leave_one_out.min()),
                max_without_one_chain=float(leave_one_out.max()))


def run(root, cache, out):
    row = recheck.checkpoint(344)
    windows = (selected_rows(root, row) if root is not None
               else saved_windows(recheck.Q04.parent, row)[0])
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
    p.add_argument("profile", type=Path, nargs="?", help="Folder created by spin_sensitivity.py --profile")
    p.add_argument("--saved", action="store_true", help="Run JAX again on the two saved #344 windows")
    p.add_argument("--check-archive", action="store_true", help="Verify hashes and recalculate the contrasts offline")
    p.add_argument("--dir", type=Path)
    p.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "qmbl-rechecks")
    a = p.parse_args()
    if a.check_archive:
        if a.profile or a.saved or a.dir:
            p.error("--check-archive uses only the saved CSV and JSON files")
        _, series = saved_windows(recheck.Q04.parent, recheck.checkpoint(344))
        print(json.dumps(summarize(series), allow_nan=False, indent=2))
    else:
        if bool(a.profile) == a.saved or not a.dir:
            p.error("Select a profile directory or --saved and supply a new --dir")
        run(a.profile.resolve() if a.profile else None, a.cache, a.dir.resolve())
