"""Frozen 114-electron microbenchmark. Do not use these short paths for energy estimates."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import sys
import time

import numpy as np
from shifted import laplacian_kinetic, signed_rows


def transitions(C, jax, jnp, cell, logpsi, moves, steps, seed, starts, scale):
    """Move kernel from 2.7.2 collect, timing includes proposals, wrapping and decisions."""
    A = jnp.asarray(cell.A)
    inv = jnp.asarray(np.linalg.inv(cell.A))
    step = scale * float(np.mean(np.linalg.norm(cell.A, axis=1))) / np.sqrt(cell.n)

    @jax.jit
    def run(key, x, la):
        def body(carry, k):
            x, la = carry
            k1, k2 = jax.random.split(k)
            delta = C._displacement(k1, x.shape, cell.n, cell.dim, moves)
            y = C._wrap_positions(x + step * delta, A, inv, cell.n, cell.dim)
            lb = jax.pure_callback(logpsi, jax.ShapeDtypeStruct(la.shape, la.dtype), y)
            accept = jnp.log(jax.random.uniform(k2, la.shape)) < 2 * (lb - la)
            return (jnp.where(accept[:, None], y, x), jnp.where(accept, lb, la)), accept
        return jax.lax.scan(body, (x, la), jax.random.split(key, steps))

    x, la = jnp.asarray(starts), jnp.asarray(logpsi(starts))
    key = jax.random.PRNGKey(seed)
    keys = jax.random.split(key, 4)
    times, accepted = [], []
    for i, k in enumerate(keys):
        t0 = time.perf_counter()
        (x, la), acc = jax.block_until_ready(run(k, x, la))
        dt = time.perf_counter() - t0
        if i:
            times.append(dt/steps)
            accepted.append(float(np.mean(np.asarray(acc))))
    np.testing.assert_allclose(logpsi(np.asarray(x)), np.asarray(la), rtol=0, atol=1e-10)
    return dict(seed=seed, steps=steps, step_bohr=step, seconds=times, acceptance=accepted), np.asarray(x)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("verifier", type=Path)
    p.add_argument("source", type=Path, help="frozen claude-pair-motion directory with train and square_114_P_57_57_30")
    p.add_argument("output", type=Path, help="new directory")
    p.add_argument("--short-moves", action="store_true", help="second pilot with more accepted transitions")
    args = p.parse_args()
    root = args.source.resolve()
    case = root / "square_114_P_57_57_30"
    args.output.mkdir(exist_ok=False)
    sys.path[:0] = list(map(str, [args.verifier.resolve(), root/"train", case]))
    import jax
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    from qrec_verify import continuum as C
    from engine import Engine
    from model import make_cfg

    result = dict(cpu_affinity=sorted(os.sched_getaffinity(0)), omp=os.environ.get("OMP_NUM_THREADS"),
                  jax=jax.__version__, numpy=np.__version__, diagnostic_only=True)
    def save():
        result["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        result["cpu_seconds"] = time.process_time()
        (args.output/"pilot.json").write_text(json.dumps(result, allow_nan=False, indent=2)+"\n")

    inst = json.loads((case/"instance.json").read_text())
    cell = C.cell_from_instance(inst)
    params_path = case/"params.npz"
    expected = "79a58f890c8f8bf092bfe17b2cd6ab25719d7010b3c304906a1b7cb92f9d0cc5"
    if hashlib.sha256(params_path.read_bytes()).hexdigest() != expected or inst["instance_id"] != "HEG2D/square_114_P_57_57_30":
        raise ValueError("use the archived checkpoint")
    with np.load(params_path) as f:
        params = dict(f)
    with np.load(case/"checks/compare-evaluators.npz") as f:
        rows, psi, ref = f["x"], f["logpsi"], f["kinetic"]
    cfg = make_cfg(nup=57, ndn=57, layers=sum(k.startswith("ws") for k in params),
                   K=params["u"].shape[1], npw=params["pw"].shape[0], H=params["b0"].size, rs=30.)
    engine = Engine(cfg, params, "double")
    def evaluate(x):
        return engine.run(params, x, 0)[:2]
    def logpsi(x):
        return signed_rows(evaluate(np.asarray(x)), len(x))[0]

    pot = jax.jit(jax.vmap(C.Ewald.build(cell.A).energy_fn(cell.n)))
    h = C.fd_step(cell)
    result["h"] = h

    def second(x, batch=256):
        log, sign, grad, _ = engine.run(params, x, 1)
        kin = laplacian_kinetic(x, evaluate, h, center=(log, sign), batch=batch)
        tg = 0.5*(grad*grad).sum(axis=1)
        return kin + np.asarray(pot(x)), log, sign, kin, tg

    def first(x):
        e, log, sign, l, g = engine.energy(params, x)
        return e, log, sign, l+g, -g

    def compare(x, label, batch=256):
        record = {}
        for name, fn in (("first", first), ("second", lambda y: second(y, batch))):
            t = time.perf_counter()
            e, log, sign, kin, tg = fn(x)
            record[name+"_s"] = (time.perf_counter()-t)/len(x)
            signed_rows((log, sign), len(x))
            values = dict(logpsi=log + 1j*np.pi*(sign<0), kinetic=kin, eloc=e, t_grad=tg)
            if not all(np.isfinite(v).all() for v in values.values()):
                raise ValueError("nonfinite energy or amplitude")
            np.savez(args.output/(label+"-"+name+".npz"), x=x, **values)
            if name == "first":
                control = values
            else:
                for k in values:
                    gap = values[k] - control[k]
                    record[k] = dict(max_abs=float(abs(gap).max()), mean_real=float(gap.real.mean()))
        result[label] = record
        print(label, record, flush=True)
        save()
        return control, values

    first(rows[:4])
    second(rows[:4])
    a, b = compare(rows, "fixture")
    for name, v in (("first", a), ("second", b)):
        result[name+"_vs_archived"] = dict(max_log=float(abs(psi-v["logpsi"]).max()),
                                           kinetic=(v["kinetic"] - ref).tolist())
    save()
    fresh = []
    scales = [0.014, 0.26] if args.short_moves else [0.08, 0.65]
    for i, mode in enumerate(("all", "one")):
        rec, x = transitions(C, jax, jnp, cell, logpsi, mode, 24, (28200 if args.short_moves else 28100)+i,
                             np.tile(rows[:16], (8, 1)), scales[i])
        print(mode, rec, flush=True)
        result[mode] = rec
        save()
        fresh.append(x)
    # Disjoint post-transition rows, eight from each family per timing sample.
    for i in range(3):
        compare(np.concatenate([x[8*i:8*i+8] for x in fresh]), "moved"+str(i))


if __name__ == "__main__":
    main()
