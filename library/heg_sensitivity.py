"""Run a reduced HEG diagnostic after checking the archived fast evaluator. Never combine as a pair."""
import argparse
import hashlib
import json
import multiprocessing
import os
from pathlib import Path
import shutil
import sys

import numpy as np
import recheck
import replay_heg as replay


def sample(k, cell, protocol, ct):
    """All-electron Gaussian proposals. NumPy random stream and a shared scale tuned only in warm-up."""
    seed, chains, keep = (protocol[name] for name in ("seed", "chains", "keep"))
    thin = max(cell.n, ct.HEG["thin"])
    minimum = max(20 * cell.n, ct.HEG["n_burn"])
    rng = np.random.default_rng(seed)
    x = (rng.random((chains, cell.n, 2)) @ cell.A).reshape(chains, -1)
    sign, lp = k.logpsi(x)
    if not np.isfinite(lp).all() or not (np.abs(sign) == 1).all():
        raise ValueError("Invalid initial amplitudes")
    step = 0.3 * ct.spacing(cell)

    def advance(n):
        moves = rng.standard_normal((n, *x.shape))
        y, ly, accepted = k.run(x, lp, step, moves, np.log(rng.random((n, chains))), cell.A)
        if not np.isfinite(ly).all():
            raise ValueError("Invalid sampled amplitudes")
        return y, ly, accepted

    count = 0
    while count < ct.burn_moves(cell, step, minimum, ct.HEG["burn_paths"]):
        x, lp, acc = advance(50)
        step *= np.exp(acc.mean() - ct.HEG["target_acc"])
        count += 50
    xs, logs, accepts = [], [], []
    for _ in range(keep):
        x, lp, acc = advance(thin)
        xs.append(x)
        logs.append(lp)
        accepts.append(acc)
    samples = np.stack(xs, axis=1).reshape(chains * keep, -1)
    logabs = np.stack(logs, axis=1).ravel()
    moves = np.concatenate(accepts).mean(0)
    sign, check = k.logpsi(samples)
    if not (np.abs(sign) == 1).all():
        raise ValueError("Invalid sampled signs")
    np.testing.assert_allclose(logabs, check, rtol=0, atol=1e-8, equal_nan=False)
    lp, lap, grad2 = k.lap(samples)
    np.testing.assert_allclose(logabs, lp, rtol=0, atol=1e-8, equal_nan=False)
    kinetic = -0.5 * (lap + grad2)
    if not np.isfinite(kinetic).all():
        raise ValueError("Non-finite kinetic energy")
    meta = dict(burn=count, step=float(step), thin=thin, acceptance=moves.tolist(),
                max_repeat_error=float(np.max(abs(logabs-check))),
                max_derivative_log_error=float(np.max(abs(logabs-lp))),
                position_sha256=hashlib.sha256(samples.tobytes()).hexdigest())
    return samples, logabs + 1j * np.angle(sign + 0j), kinetic, meta


def score(cell, samples, kinetic, plan, ct):
    import jax
    import jax.numpy as jnp
    from qrec_verify import stats
    jax.config.update("jax_enable_x64", True)
    ewald = ct.Ewald.build(cell.A)
    gate = ct.hamiltonian_gate(cell, ewald)
    if not gate["pass"]:
        raise ValueError("The Ewald check failed")
    potential = jax.jit(jax.vmap(ewald.energy_fn(cell.n)))
    v = np.concatenate([np.asarray(potential(jnp.asarray(x))) for x in np.array_split(samples, len(samples)//4)])
    e = ((kinetic + v) / cell.n).reshape(plan["chains"], plan["keep"])
    if not np.isfinite(e).all():
        raise ValueError("Non-finite local energy")
    means = e.mean(1)
    sd = float(means.std(ddof=1) / np.sqrt(len(means)))
    half = e.shape[1] // 2
    batches = e.reshape(-1, 16).mean(1)
    block = float(batches.std(ddof=1)/np.sqrt(len(batches)))
    rhat = float(stats.rhat(e)["rhat"])
    return dict(hamiltonian=gate, mean=float(means.mean()), chain_means=means.tolist(),
                se_between_chains=sd, se_blocks_16=block, sensitivity_scale=max(sd, block),
                split_rhat=rhat if np.isfinite(rhat) else None,
                early=float(e[:, :half].mean()), late=float(e[:, half:].mean()))


def run(row, inputs, top, out, ct, revision, repeat=False):
    k, inst, lib = replay.load_kernel(top, inputs, row)
    cell = ct.cell_from_instance(inst)
    n = int(row["pr"])
    plan = dict(diagnostic_only=True, claim_ready=False, pr=n, seed=(9182000 if repeat else 8272000)+n,
                chains=4, keep=64 if repeat else 32,
                checkpoint=row["weights_sha256"], state=row["state_sha256"], instance=row["instance_sha256"],
                library_sha256=lib, kernel=replay.FIXED, verifier=revision,
                description="NumPy Gaussian all-electron Metropolis, verifier warm-up rule and Ewald operator")
    (out / "plan.json").write_text(json.dumps(plan, indent=2) + "\n")
    x, lp, kinetic, meta = sample(k, cell, plan, ct)
    np.savez(out / "samples.npz", x=x, logpsi=lp, kinetic=kinetic)
    result = dict(plan=plan, sampling=meta, estimator=score(cell, x, kinetic, plan, ct))
    (out / "diagnostic.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    return result


def check_samples(out, args):
    """Re-evaluate each retained position in the isolated, packaged state."""
    from qrec_verify import compare, external as ex
    import jax
    jax.config.update("jax_enable_x64", True)
    inst = json.loads(Path(args[1]).read_text())
    with np.load(out / "samples.npz", allow_pickle=False) as z:
        path = out / "amplitudes.npz"
        np.savez(path, x=z["x"], logpsi=z["logpsi"])
    state = ex.load_state(args[3], args[5], inst, read_only=[str(out)])
    try:
        result = compare.replay(inst, state, path, atol=1e-7, rtol=1e-7, chunk=8)
    finally:
        state.close()
    (out / "comparison.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if not result["pass"]:
        raise ValueError("Sampled reference mismatch")
    return result


def on_same_draws(new, old, old_kinetic, n):
    """Describe a change of evaluator at fixed points, never a change of sampled mean."""
    delta = old - new["logpsi"]
    kinetic = (old_kinetic - new["kinetic"]) / n
    if not np.isfinite(delta).all() or not np.isfinite(kinetic).all():
        raise ValueError("Non-finite cross-check")
    # An additive constant in log|psi| has no effect on a Metropolis ratio.
    return dict(samples=len(delta), log_abs_max=float(np.max(abs(delta.real))),
                log_abs_range=float(np.ptp(delta.real)),
                phase_max=float(np.max(abs(np.angle(np.exp(1j * delta.imag))))),
                kinetic_mean_per_e=float(kinetic.mean()),
                kinetic_rms_per_e=float(np.sqrt(np.mean(kinetic**2))),
                kinetic_max_abs_per_e=float(np.max(abs(kinetic))))


def evaluate_old(row, cache, out):
    """A clean process keeps the two Python loaders and binaries separate."""
    k, inst, lib = replay.load_kernel(out / "old", cache, row)
    with np.load(out / "samples.npz", allow_pickle=False) as z:
        x = z["x"]
        sign, la = k.logpsi(x)
        if not (np.abs(sign) == 1).all():
            raise ValueError("Invalid old sign")
        logabs, lap, grad2 = k.lap(x)
        np.testing.assert_allclose(logabs, la, rtol=0, atol=1e-8, equal_nan=False)
        report = on_same_draws(z, la + 1j * np.angle(sign + 0j), -0.5 * (lap + grad2), inst["n_sites"])
        report.update(kernel=replay.OLD, library_sha256=lib, diagnostic_only=True,
                      position_sha256=hashlib.sha256(x.tobytes()).hexdigest())
    (out / "old.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


def sources(cache, root, revision):
    (root / "kernels").mkdir(parents=True, exist_ok=False)
    pins = json.loads((recheck.TABLE.parent / "sources.json").read_text())[revision]
    for f, sha in pins.items():
        src = recheck.materialize(cache / "sources" / revision, f, replay.SOURCE.format(revision, f), sha)
        shutil.copyfile(src, root / "kernels" / f)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pr", type=int)
    p.add_argument("--q04", action="store_true", help="Use the archived Q-04 weights if replaced")
    p.add_argument("--repeat", action="store_true", help="Separate preassigned seed and 64 draws per chain")
    p.add_argument("--compare-old", action="store_true", help="Evaluate the old kernel on these same draws")
    p.add_argument("--dir", type=Path, required=True)
    p.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "qmbl-rechecks")
    a = p.parse_args()
    if not __debug__ or os.environ.get("KDEF") or os.environ.get("KTAG"):
        p.error("Require assertions and default compiler settings")
    try:
        row = recheck.checkpoint(a.pr, q04=a.q04)
    except ValueError as e:
        p.error(str(e))
    if not row or row["category"] not in {"capped-sjb", "capped-flow", "crowding-backflow"}:
        p.error("Only archived HEG states are supported")
    os.environ["JAX_ENABLE_X64"] = "1"
    sys.path.insert(0, str(recheck.ROOT))
    import verify
    revision = verify.bundle_revision()
    sys.path.insert(0, str(verify.BUNDLE))
    from qrec_verify import continuum as ct
    cache = (a.cache / str(a.pr) / row["weights_sha256"]).resolve()
    args = recheck.inputs(row, cache)
    out = a.dir.resolve()
    sources(a.cache, out, replay.FIXED)
    result = run(row, cache, out, out, ct, revision, repeat=a.repeat)
    result["sampled_reference"] = check_samples(out, args)
    if a.compare_old:
        sources(a.cache, out / "old", replay.OLD)
        child = multiprocessing.get_context("spawn").Process(target=evaluate_old, args=(row, cache, out))
        child.start()
        child.join()
        if child.exitcode != 0:
            raise RuntimeError(f"Old evaluator exited {child.exitcode}")
        result["old_on_corrected_draws"] = json.loads((out / "old.json").read_text())
        if result["sampling"]["position_sha256"] != result["old_on_corrected_draws"]["position_sha256"]:
            raise ValueError("Cross-check did not use the same configurations")
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
