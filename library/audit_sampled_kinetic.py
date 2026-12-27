"""Check the kinetic energy on retained HEG configurations. No sampling or scoring."""
import argparse
import hashlib
import json
import multiprocessing as mp
import os
from pathlib import Path
import sys
import tempfile

import numpy as np

import heg_sensitivity
import kinetic_trace
import recheck
import replay_heg

HERE = recheck.TABLE.parent / "followup"
FIXTURES = HERE / "heg_positions"
CRITERIA = ("first", "closest_pair", "lowest_log_amplitude", "largest_absolute_kinetic")


def select(distance, logabs, kinetic):
    """Select without replacement. Break ties by archive index."""
    n = len(distance)
    orders = (np.arange(n), distance, logabs, -np.abs(kinetic))
    if n < 4 or any(np.shape(a) != (n,) or not np.isfinite(a).all() for a in orders):
        raise ValueError("Malformed ranking vector")
    picked = []
    for order in orders:
        picked.append(next(int(i) for i in np.argsort(order, kind="stable") if i not in picked))
    return dict(zip(CRITERIA, picked))


def position_hash(x):
    return hashlib.sha256(np.asarray(x, dtype="<f8").tobytes()).hexdigest()


def archive(n):
    record = json.loads((HERE / "sampled_heg.json").read_text())[str(n)]
    row = recheck.checkpoint(n)
    if row["weights_sha256"] != record["plan"]["checkpoint"]:
        row = recheck.checkpoint(n, q04=True)
    if any(record["plan"][key] != row[col] for key, col in (
            ("checkpoint", "weights_sha256"), ("state", "state_sha256"), ("instance", "instance_sha256"))):
        raise ValueError("Sample archive and pinned inputs differ")
    return row, record["sampling"]["position_sha256"]


def extract(path, cell, n, digest):
    from qrec_verify.heg_diagnostics import closest_pairs
    with np.load(path, allow_pickle=False) as values:
        x, logabs, kinetic = values["x"], values["logpsi"].real, values["kinetic"]
    if x.shape != (256, cell.n * 2) or position_hash(x) != digest:
        raise ValueError("Expected the exact 256 archived positions in their original order")
    idx = select(closest_pairs(cell, x), logabs, kinetic)
    rows = list(idx.values())
    return dict(pr=n, archive_sha256=digest, indices=idx, selected_sha256=position_hash(x[rows]),
                x=x[rows].tolist(), kinetic=kinetic[rows].tolist())


def fixture_arrays(data, n, digest, sites):
    idx = data["indices"]
    x = np.asarray(data["x"], float)
    kin = np.asarray(data["kinetic"], float)
    if (data["pr"] != n or data["archive_sha256"] != digest or tuple(idx) != CRITERIA
            or idx["first"] != 0 or len(set(idx.values())) != 4
            or any(type(i) is not int or not 0 <= i < 256 for i in idx.values())
            or x.shape != (4, 2*sites) or kin.shape != (4,)
            or not np.isfinite(x).all() or not np.isfinite(kin).all()
            or position_hash(x) != data["selected_sha256"]):
        raise ValueError("Invalid configuration fixture")
    return x, kin


def evaluate_kernel(top, cache, inputs, row, rev, x):
    # Run each implementation in a separate interpreter with a fresh build directory.
    heg_sensitivity.sources(cache, top, rev)
    kernel, inst, sha = replay_heg.load_kernel(top, inputs, row)
    if inst["n_sites"] * 2 != x.shape[1]:
        raise ValueError("Kernel dimension mismatch")
    logabs, lap, grad2 = kernel.lap(x)
    energy = -0.5 * (lap + grad2)
    (top / "result.json").write_text(json.dumps(dict(binary=sha, kinetic=energy.tolist(),
                                                        logabs=logabs.tolist()), allow_nan=False))


def build(cache, inputs, row, rev, x):
    with tempfile.TemporaryDirectory() as tmp:
        top = Path(tmp)
        child = mp.get_context("spawn").Process(target=evaluate_kernel,
                  args=(top, cache, inputs, row, rev, x))
        child.start()
        child.join()
        if child.exitcode:
            raise RuntimeError(f"Kernel exited {child.exitcode}")
        return json.loads((top / "result.json").read_text())


def reference(n, inst, inputs, args, x):
    import jax
    import jax.numpy as jnp
    from qrec_verify import external, molecule
    if n in kinetic_trace.PINS:
        state = kinetic_trace.reviewed_build(n, inputs / "state.py")(inst)
        with np.load(inputs / "params.npz", allow_pickle=False) as z:
            params = {k: jnp.asarray(v) for k, v in z.items()}
        method = kinetic_trace.inverse_flow if n in kinetic_trace.FLOW else kinetic_trace.direct
        return method.__name__, method(state, params, x)
    state = external.load_state(args[3], args[5], inst)
    try:
        lp = jax.jit(lambda y: state.model.apply(state.variables, y))
        kinetic = jax.jit(molecule.kinetic_parts_batched(lp, x.shape[1], "revrev"))
        values = np.array([np.asarray(kinetic(jnp.asarray(row[None, :]))[0])[0] for row in x])
        np.testing.assert_allclose(values.imag, 0., rtol=0, atol=1e-10, equal_nan=False)
        return "revrev", values.real
    finally:
        state.close()


def run(n, cache, fixture, sample_file=None):
    import jax
    jax.config.update("jax_enable_x64", True)
    sys.path.insert(0, str(recheck.ROOT))
    import verify
    revision = verify.bundle_revision()
    sys.path.insert(0, str(verify.BUNDLE))
    from qrec_verify import continuum, heg_diagnostics
    row, digest = archive(n)
    inputs = (cache / str(n) / row["weights_sha256"]).resolve()
    args = recheck.inputs(row, inputs)
    inst = json.loads((inputs / "instance.json").read_text())
    cell = continuum.cell_from_instance(inst)
    if sample_file:
        return extract(sample_file, cell, n, digest)
    data = json.loads(fixture.read_text())
    x, saved = fixture_arrays(data, n, digest, cell.n)
    fixed = build(cache, inputs, row, replay_heg.FIXED, x)
    old = build(cache, inputs, row, replay_heg.OLD, x)
    method, ref = reference(n, inst, inputs, args, x)
    report = heg_diagnostics.kinetic_report(cell, x, fixed["logabs"], saved, fixed["kinetic"], ref)
    limit = 1e-7 + 1e-7 * abs(ref)
    errors = {}
    for name, candidate in (("saved", saved), ("fixed", fixed["kinetic"]), ("old", old["kinetic"])):
        diff = np.abs(candidate - ref)
        errors[name] = dict(max_abs_ha=float(diff.max()), within_tolerance=int(np.sum(diff <= limit)))
    return dict(pr=n, instance=row["instance"], checkpoint=row["weights_sha256"], verifier=revision,
                diagnostic_only=True, claim_ready=False, method=method, fixture_sha256=recheck.digest(fixture),
                jax=jax.__version__, fixed=fixed, old=old, reference_ha=ref.tolist(), errors=errors,
                diagnostics=report["comparisons"], alerts=report["alerts"])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pr", type=int)
    p.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "qmbl-rechecks")
    p.add_argument("--extract", type=Path, help="Only extract a fixture from the original samples.npz")
    p.add_argument("--out", type=Path, required=True, help="New JSON report or extracted fixture")
    a = p.parse_args()
    if not __debug__ or os.environ.get("KDEF") or os.environ.get("KTAG") or a.out.exists():
        p.error("Use a fresh output path, enabled assertions and default compiler settings")
    result = run(a.pr, a.cache, FIXTURES / f"{a.pr}.json", a.extract)
    with a.out.open("x") as f:
        json.dump(result, f, allow_nan=False)
        f.write("\n")
    if not a.extract:
        print(a.pr, result["method"], result["errors"], result["alerts"])
        return int(any(result["errors"][key]["within_tolerance"] != 4 for key in ("fixed", "saved")))


if __name__ == "__main__":
    sys.exit(main())
