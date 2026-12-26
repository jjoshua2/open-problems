"""Reconstruct archived Q-04 first samplers. Only --production runs the retained steps."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import sys

import numpy as np
import recheck
import replay_heg as kernels


def archive(pr, inst):
    """Use only first-variant scorecards named by the saved combination."""
    pairs = []
    for entry in sorted((recheck.ROOT / "data").glob("Q-04*/entry.json")):
        result = json.loads(entry.read_text())
        if result["instance_id"] != inst or result.get("variants") != ["first", "first"]:
            continue
        paths = [entry.parent / f"score_{m['seed']}.json" for m in result["measurements"]]
        if len(paths) != 2 or not all(p.is_file() for p in paths):
            continue
        cards = [json.loads(p.read_text()) for p in paths]
        if not all(c.get("state") == f"code/{pr}/ck.npz" for c in cards):
            continue
        for p, c, m in zip(paths, cards, result["measurements"]):
            if (c["instance_id"] != inst or c["moves"] != "all" or c["variant"] != "first"
                    or c["seed"] != m["seed"] or c["n_chains"] != 128
                    or c["energy_per_site"] != m["energy_per_site"]
                    or "C++ kernel" not in c.get("evaluator", "")
                    or not 0 < c["step_bohr"] < math.inf):
                raise ValueError(f"Unexpected scorecard {p}")
        pairs.append(list(zip(paths, cards)))
    if len(pairs) != 1:
        raise ValueError(f"Expected one archived Q-04 pair for #{pr}, found {len(pairs)}")
    return pairs[0]


def historical_moves(n, reported):
    """v1.14.3 records the minimum, then runs whole 50-move chunks."""
    minimum = max(2000, 20 * n)
    if reported != minimum:
        raise ValueError(f"Expected {minimum} moves, found {reported}")
    return 50 * ((minimum + 49) // 50)


def compare_estimates(card, observed):
    """Require a match of both quoted numbers and all retention counts."""
    keys = ("n_samples", "n_chains", "n_steps")
    if any(card[k] != observed[k] for k in keys):
        raise ValueError("Mismatched retained sample count")
    errors = {}
    for key in ("energy_per_site", "sigma_per_site", "variance_total"):
        if not all(math.isfinite(r[key]) for r in (card, observed)):
            raise ValueError(f"Nonfinite {key}")
        errors[key] = float(observed[key] - card[key])
    return dict(retained={key: observed[key] for key in keys}, differences=errors,
                matches=all(abs(x) <= 1e-12 for x in errors.values()),
                **{key: observed[key] for key in errors})


def production_series(k, inst, cell, card, key, x, la, step, one):
    """Use a historical kernel for moves and kinetic energy, verifier Ewald and statistics.

    This is a reproduction test. It deliberately emits no scorecard or qualifying gates.
    """
    import jax
    import jax.numpy as jnp
    from qrec_verify import continuum as ct, measure
    nc, steps, n = card["n_chains"], card["n_steps"], cell.n
    if (nc, steps, card["n_samples"], card["budget_samples"]) != (128, 512, 65536, 65536):
        raise ValueError("Expected a full Q-04 first run")
    thin = max(n, ct.HEG["thin"])
    rnd = jax.jit(lambda sub: jax.vmap(one)(jax.random.split(sub, thin)))
    ewald = ct.Ewald.build(cell.A)
    check = ct.hamiltonian_gate(cell, ewald)
    if not check["pass"]:
        raise ValueError("Ewald check failed")
    potential = jax.jit(jax.vmap(ewald.energy_fn(n)))
    batch = 16 if n <= 57 else 4
    es, logs, changed = [], [], []
    positions = hashlib.sha256()
    worst = 0.
    accepted = 0
    for i in range(steps):
        prev = x
        key, sub = jax.random.split(key)
        moves, thresholds = rnd(sub)
        x, la, acc = k.run(x, la, float(step), np.asarray(moves), np.asarray(thresholds), cell.A)
        accepted += int(acc.sum())
        positions.update(x.tobytes())
        changed.append(np.any(x != prev, axis=1))
        lp, lap, g2 = k.lap(x)
        np.testing.assert_allclose(lp, la, rtol=0, atol=1e-8, equal_nan=False)
        worst = max(worst, float(np.max(np.abs(la - lp))))
        v = np.concatenate([np.asarray(potential(x[j:j + batch])) for j in range(0, nc, batch)])
        total = v - .5 * (lap + g2)
        if not np.isfinite(total).all() or not np.isfinite(la).all():
            raise ValueError("Invalid energy or amplitude")
        es.append(total)
        logs.append(la)
        if (i + 1) % 64 == 0:
            print(card["seed"], (i + 1) * nc, "samples", flush=True)
    e = np.stack(es, axis=1)
    series = dict(e_loc=e, logabs=np.stack(logs, axis=1),
                  acc=np.stack(changed, axis=1).reshape(nc, -1, 8).mean(2))
    observed = measure.scorecard(inst, series)
    result = compare_estimates(card, observed)
    result.update(thin=thin, hamiltonian=check, positions_step_major_sha256=positions.hexdigest(),
                  energy_chain_major_sha256=hashlib.sha256(e.tobytes()).hexdigest(),
                  accepted_moves=accepted, proposed_moves=nc * steps * thin, max_log_difference=worst,
                  mean_blocks_per_site=(e.reshape(nc, -1, 32).mean(axis=(0, 2)) / n).tolist())
    return result


def replay(k, cell, card, adaptive=False, production=None):
    import jax
    import jax.numpy as jnp
    from qrec_verify import continuum as ct, molecule as mol

    # Same float64 random stream, wrap, 50-move chunks and reduction order as
    # vfast.py's _runner and the verifier's collect. Use the kernel for the
    # initial log amplitudes too. Inspect the discrepancy if a replay diverges.
    n, dim, nc = cell.n, cell.dim, card["n_chains"]
    shape = (nc, n * dim)

    def one(key):
        k1, k2 = jax.random.split(key)
        return mol._displacement(k1, shape, n, dim, "all"), jnp.log(jax.random.uniform(k2, (nc,)))

    rnd = jax.jit(lambda key: jax.vmap(one)(jax.random.split(key, 50)))
    key, start = jax.random.split(jax.random.PRNGKey(card["seed"]))
    x = np.asarray((jax.random.uniform(start, (nc, n, dim)) @ jnp.asarray(cell.A)).reshape(shape))
    signs, la = k.logpsi(x)
    if not np.isfinite(la).all() or not (np.abs(signs) == 1).all():
        raise ValueError("Invalid initial amplitude")
    step = 0.3 * float(np.mean(np.linalg.norm(cell.A, axis=1))) / n ** (1.0 / dim)
    start_step = step
    minimum = card["n_burn"]
    historical = historical_moves(n, minimum)
    hits = []
    while len(hits) * 50 < (ct.burn_moves(cell, step, minimum, ct.HEG["burn_paths"])
                            if adaptive else historical):
        key, sub = jax.random.split(key)
        moves, thresholds = rnd(sub)
        x, la, acc = k.run(x, la, float(step), np.asarray(moves), np.asarray(thresholds), cell.A)
        if not np.isfinite(la).all() or not np.isin(acc, (0, 1)).all():
            raise ValueError("Invalid trajectory")
        hits.append(int(acc.sum()))
        step *= float(np.exp(np.mean(np.asarray(jnp.asarray(acc).mean(0))) - ct.HEG["target_acc"]))
    saved = card["step_bohr"]
    result = dict(seed=card["seed"], start_step=start_step, step_bohr=step, archived_step_bohr=saved,
                  n_burn=50 * len(hits), archived_n_burn=card["n_burn"], accepted_by_chunk=hits,
                  end_position_sha256=hashlib.sha256(x.tobytes()).hexdigest(),
                  matches=len(hits) * 50 == historical and math.isclose(step, saved, rel_tol=1e-12))
    if production is not None:
        result["production"] = production_series(k, production, cell, card, key, x, la, step, one)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pr", type=int)
    p.add_argument("--q04", action="store_true", help="Use the earlier Q-04 weights if replaced")
    p.add_argument("--dir", type=Path, required=True)
    p.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "qmbl-rechecks")
    p.add_argument("--old", action="store_true")
    group = p.add_mutually_exclusive_group()
    group.add_argument("--adaptive", action="store_true",
                       help="Use the newer step-dependent stop for a sensitivity check only")
    group.add_argument("--production", action="store_true",
                       help="Include all retained steps and compare energies, errors and variances")
    a = p.parse_args()
    if not __debug__ or os.environ.get("KDEF") or os.environ.get("KTAG"):
        p.error("Require assertions and default compiler configuration")
    try:
        row = recheck.checkpoint(a.pr, q04=a.q04)
    except ValueError as e:
        p.error(str(e))
    if not row or row["category"] not in {"capped-sjb", "capped-flow", "crowding-backflow"}:
        p.error("Use a flagged square HEG2D entry. Include --q04 for a replaced checkpoint.")
    pair = archive(a.pr, row["instance"])
    sys.path.insert(0, str(recheck.ROOT / "verifier"))
    import jax
    jax.config.update("jax_enable_x64", True)
    from qrec_verify import continuum as ct
    root = a.dir.resolve()
    root.mkdir(parents=True, exist_ok=False)
    cache = (a.cache / str(a.pr) / row["weights_sha256"]).resolve()
    recheck.inputs(row, cache)
    rev = kernels.OLD if a.old else kernels.FIXED
    pins = json.loads((recheck.TABLE.parent / "sources.json").read_text())[rev]
    (root / "kernels").mkdir()
    for name, sha in pins.items():
        src = recheck.materialize(a.cache / "sources" / rev, name, kernels.SOURCE.format(rev, name), sha)
        shutil.copyfile(src, root / "kernels" / name)
    k, inst, lib = kernels.load_kernel(root, cache, row)
    cell = ct.cell_from_instance(inst)
    result = dict(diagnostic_only=True, pr=a.pr, instance=row["instance"], kernel=rev, library_sha256=lib,
                  state_sha256=row["state_sha256"], checkpoint_sha256=row["weights_sha256"],
                  verifier=(recheck.ROOT / "verifier" / "REVISION").read_text().strip(),
                  jax=jax.__version__, stopping_rule="adaptive" if a.adaptive else "v1.14.3",
                  trajectories=[])
    for path, card in pair:
        record = replay(k, cell, card, adaptive=a.adaptive, production=inst if a.production else None)
        record.update(scorecard=str(path.relative_to(recheck.ROOT)), scorecard_sha256=recheck.digest(path))
        result["trajectories"].append(record)
        if a.production:
            print("Difference from archive", record["production"]["differences"], flush=True)
        print(a.pr, rev[:8], record["seed"], record["step_bohr"], record["archived_step_bohr"],
              record["matches"], flush=True)
        (root / "tuning.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
