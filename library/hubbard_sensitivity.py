"""Reproduce a small independent Hubbard diagnostic. This never writes a scorecard."""
import argparse
import csv
import ctypes as ct
import json
import os
from pathlib import Path
import shutil
import sys
import types

import numpy as np
import recheck


def parameters(module, weights, plan):
    """Build the submitted C structures, keeping all arrays alive until sampling finishes."""
    arrays = []
    def addr(value, dtype=np.float64):
        buf = np.ascontiguousarray(value, dtype)
        arrays.append(buf)
        return ct.c_void_p(buf.ctypes.data)

    size = plan["sites"]
    count = 2 * plan["same_spin_particles"]
    pfaffian = hasattr(module, "RPar")
    p = module.Pars()
    w = dict(weights)
    if pfaffian:
        if int(w["L"]) != size or int(w["N"]) != count or w["F"].shape != (2 * size, 2 * size):
            raise ValueError("Inconsistent paired state")
        w["Phi"] = np.zeros((2 * size, count))
    else:
        lx, ly = map(int, w["geo"][:2])
        if lx * ly != size or w["Phi"].shape != (2 * size, count):
            raise ValueError("Inconsistent determinant")
        x, y = np.divmod(np.arange(size), ly)

        def site(i, j):
            return ((x + i) % lx) * ly + (y + j) % ly

        w["nn"] = np.stack([site(0, 1), site(0, -1), site(1, 0), site(-1, 0)], axis=1)
        w["dg"] = np.stack([site(i, j) for i in (1, -1) for j in (1, -1)], axis=1)
        w["nbB"] = np.stack([site(*ij) for ij in module.slots(lx, ly)], axis=1)

    p.L, p.N, p.KB = size, count, w["nbB"].shape[1]
    p.U, p.t2 = float(w["U"]), float(w.get("t2", 0.))
    if p.KB != len(w["b"]):
        raise ValueError("Unexpected number of backflow slots")
    for key in ("nn", "nbB", "dg"):
        setattr(p, key, addr(w[key], np.int32).value)
    for key in module.KEYS + tuple(k for k in getattr(module, "SIGNS", ()) if k in w):
        setattr(p, key, addr(w[key]).value)
    if not pfaffian:
        return arrays, (0, ct.byref(p))  # crun's first argument selects double precision

    r = module.RPar()
    r.ns, r.nsh, r.ncl = w["nbS"].shape[1], int(w["nsh"]), int(w["ncl"])
    for key in ("nbS", "shS", "ycl"):
        setattr(r, key, addr(w[key], np.int32).value)
    for key in module.RKEYS:
        setattr(r, key, addr(w[key]).value)
    return arrays, (ct.byref(p), addr(w["F"]), ct.byref(r), addr(w["coef"]), ct.c_double(float(w["c0"])))


def sample(source, plan):
    # Only run the archived host implementations. All source files and weights have been hashed.
    module = types.ModuleType("pinned_host")
    module.__file__ = str(source / "state.py")
    exec(compile((source / "state.py").read_bytes(), module.__file__, "exec"), module.__dict__)
    lib = module.library()
    with np.load(source / "params.npz", allow_pickle=False) as z:
        arrays, prefix = parameters(module, z, plan)
    run = lib.wrun if hasattr(module, "RPar") else lib.crun
    size, draws, chains = plan["sites"], plan["draws"], plan["chains"]
    generator = np.random.default_rng(plan["seed"])
    start = np.zeros((chains, size), np.int8)
    for row in start:
        for bit in (1, 2):
            row[generator.choice(size, plan["same_spin_particles"], replace=False)] |= bit
    seeds = generator.bit_generator.random_raw((chains, 4))
    positions = np.zeros((draws, chains, size), np.int8)
    energy = np.zeros((draws, chains))
    logabs = np.zeros_like(energy)
    info = np.zeros(3)

    def ptr(a):
        return ct.c_void_p(a.ctypes.data)

    bad = run(*prefix, chains, ptr(start), ptr(seeds), plan["burn"], draws, plan["thin"],
              ct.c_double(plan["pswap"]), ct.c_double(plan["pany"]), plan["refresh_interval"],
              ptr(positions), None if plan["reweight_target"] else ptr(energy), ptr(logabs), ptr(info))
    if bad or info[2] or not 0 < info[0] < 1 or not 0 <= info[1] < 1e-5:
        raise ValueError(f"Chain initialization, acceptance or rebuild check failed: {info}")
    for bit in (1, 2):
        if not np.all(((positions & bit) != 0).sum(-1) == plan["same_spin_particles"]):
            raise ValueError("Wrong spin sector")
    if not np.isfinite(energy).all() or not np.isfinite(logabs).all():
        raise ValueError("Nonfinite chain data")
    stats = dict(library_sha256=recheck.digest(Path(lib._name)), acceptance=float(info[0]),
                 refresh_max_error=float(info[1]))
    return dict(x=positions, energy=energy, logabs=logabs, info=info), stats


def estimate(energies, weights, size):
    """Delete one complete chain at a time, including that chain's normalization."""
    if (energies.shape != weights.shape or energies.ndim != 2 or energies.shape[1] < 2
            or not np.isfinite(energies).all() or not np.isfinite(weights).all()
            or np.any(weights < 0) or np.any(weights.sum(axis=0) <= 0)):
        raise ValueError("Invalid energy or weight array")
    a = (weights * energies).sum(axis=0) / size
    b = weights.sum(axis=0)
    leave_one_out = (a.sum() - a) / (b.sum() - b)
    se = np.sqrt((len(a) - 1) * leave_one_out.var())
    return dict(per_chain=(a / b).tolist(), mean=float(a.sum() / b.sum()), se_jackknife=float(se))


def check(sources, plan, draws, out):
    sys.path.insert(0, str(recheck.ROOT))
    import verify
    revision = verify.bundle_revision()
    sys.path.insert(0, str(verify.BUNDLE))
    import jax
    jax.config.update("jax_enable_x64", True)
    from qrec_verify import external, hamiltonians, score

    inst = json.loads(Path(sources[1]).read_text())
    size = inst["n_sites"]
    use = slice(None) if plan["reweight_target"] else [0, -1]
    positions = draws["x"][use]
    x = np.concatenate([positions >> 1, positions & 1], axis=-1).reshape(-1, 2 * size)
    # The compiled host keeps an inverse and update buffers per independent
    # row. Asking for all endpoints at once can keep gigabytes live throughout
    # the comparison. Keep the entire connected set for each endpoint together.
    batch = 1 if size >= 192 else 4
    state = external.load_state(sources[3], sources[5], inst, chunk=65536, read_only=[str(out)])
    try:
        system = hamiltonians.build(inst)
        lp = np.concatenate([state.host(x[i:i+batch]).real for i in range(0, len(x), batch)])
        ref = np.concatenate([score.generic_local_energy(system, state.model, state.variables,
                                                         x[i:i+batch], 8192) for i in range(0, len(x), batch)])
    finally:
        state.close()
    if not np.isfinite(ref).all() or np.max(abs(ref.imag)) >= 1e-6 or not np.isfinite(lp).all():
        raise ValueError("Invalid verifier reference")
    ref = ref.real.reshape(-1, plan["chains"])
    delta = lp.reshape(ref.shape) - draws["logabs"][use]
    if plan["reweight_target"]:
        # #254 multiplies the proposal state by an energy-dependent correction.
        w = np.exp(2 * (delta - delta.max()))
        result = estimate(ref, w, size)
        cross = dict(method="ratio estimate using every target energy from research-stable",
                     weight_ess=float(w.sum()**2 / np.sum(w*w)), max_weight_fraction=float(w.max() / w.sum()),
                     weight_sum_by_chain=w.sum(axis=0).tolist())
    else:
        e = draws["energy"]
        err = np.max(abs(ref - e[use]))
        logerr = np.max(abs(delta))
        if err >= 1e-5 or logerr >= 1e-6:
            raise ValueError(f"Mismatch with archived host: energy {err}, log amplitude {logerr}")
        result = estimate(e, np.ones_like(e), size)
        cross = dict(method="first and last draw per chain", max_abs_total=float(err),
                     max_abs_log_amplitude=float(logerr))
    return dict(evidence="independent short diagnostic only", claim_ready=False, plan=plan,
                verifier=revision, estimator=result, check=dict(n=len(x), batch=batch, **cross))


def prepare(n, cache, out, contrast=False):
    with recheck.TABLE.open(newline="") as f:
        row = next((r for r in csv.DictReader(f) if r["pr"] == str(n)), None)
    if not row or n not in (253, 254, 318, 449, 450, 451) or row["framework"] != "python":
        raise ValueError("Choose an archived Hubbard state from the audit")
    cache = cache / str(n) / row["weights_sha256"]
    sources = recheck.inputs(row, cache)
    inst = json.loads(Path(sources[1]).read_text())
    pins = json.loads((recheck.TABLE.parent / "host_sources.json").read_text())[str(n)]
    out.mkdir(parents=True, exist_ok=False)
    code = out / "source"
    code.mkdir()
    files = {"state.py": row["state_sha256"], "params.npz": row["weights_sha256"]}
    files.update({Path(p).name: sha for p, sha in pins["sources"].items()})
    for name, sha in files.items():
        recheck.check(Path(shutil.copyfile(cache / name, code / name)), sha)
    pf = n not in (254, 318)
    plan = dict(pr=n, seed=5538400 + n, chains=4, burn=256, thin=4 if n == 254 else 1,
                draws=16 if n == 254 else 64, sites=inst["n_sites"], same_spin_particles=inst["params"]["Nf"],
                sources=pins, instance=row["instance_sha256"], checkpoint=row["weights_sha256"],
                state=row["state_sha256"], pswap=0., pany=0.25, refresh_interval=40 if pf else 4,
                sampler="prf.cpp wrun" if pf else "cbf.cpp crun", diagnostic_only=True, reweight_target=n == 254)
    if contrast:
        plan.update(seed=7245000 + n, chains=16)
        (out / "plan.json").write_text(json.dumps(dict(plan, burn=[1, 256]), indent=2) + "\n")
    else:
        (out / "plan.json").write_text(json.dumps(plan, indent=2) + "\n")
    return sources, code, plan


def paired_change(short, long):
    """Delete the same chain from both estimates, renormalizing each window separately."""
    if not (short["plan"]["burn"] == 1 and long["plan"]["burn"] == 256 and
            dict(short["plan"], burn=256) == long["plan"]):
        raise ValueError("Mismatched sampling plans")

    def estimate_without_one(result):
        x = np.asarray(result["estimator"]["per_chain"])
        if result["plan"]["reweight_target"]:
            weights = np.asarray(result["check"]["weight_sum_by_chain"])
        else:
            weights = np.ones_like(x)
        if (x.shape != (result["plan"]["chains"],) or weights.shape != x.shape
                or not np.isfinite(x).all() or not np.isfinite(weights).all()
                or np.any(weights <= 0) or np.any(weights.sum() - weights <= 0)):
            raise ValueError("Invalid chain contributions")
        terms = x * weights
        np.testing.assert_allclose(terms.sum() / weights.sum(), result["estimator"]["mean"],
                                   atol=1e-12, rtol=0)
        return (terms.sum() - terms) / (weights.sum() - weights)

    changes = estimate_without_one(short) - estimate_without_one(long)
    return dict(short_minus_long=short["estimator"]["mean"] - long["estimator"]["mean"],
                paired_jackknife_se=float(np.sqrt((len(changes)-1) * changes.var())))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("pr", type=int)
    ap.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "qmbl-rechecks")
    ap.add_argument("--dir", type=Path, required=True)
    ap.add_argument("--contrast", action="store_true",
                    help="Use 16 new chains with matched seeds for 1 and 256 warm-up sweeps")
    a = ap.parse_args()
    out = a.dir.resolve()
    sources, code, plan = prepare(a.pr, a.cache, out, contrast=a.contrast)
    os.environ["QMBL_BUILD_DIR"] = str(out / "build")
    windows = []
    for burn in ((1, 256) if a.contrast else (plan["burn"],)):
        current = dict(plan, burn=burn)
        draws, sampling = sample(code, current)
        np.savez(out / (f"sample-{burn}.npz" if a.contrast else "sample.npz"), **draws)
        result = check(sources, current, draws, out)
        result["sampling"] = sampling
        print(json.dumps(result["estimator"]))
        if a.contrast:
            (out / f"window-{burn}.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
            windows.append(result)
    if a.contrast:
        result = dict(diagnostic_only=True, claim_ready=False, short=windows[0], long=windows[1],
                      **paired_change(*windows))
    (out / "diagnostic.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
