"""Reproduce the long-warm-up spin diagnostic. Only verify.py pair can provide a standard pair."""
import argparse
import csv
import ctypes
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import recheck

REV = "60ea2a5484b5bca83538671f8f8b84acee0207a2"
BASE = f"https://raw.githubusercontent.com/jjoshua2/open-problems/{REV}/research/lattice-energy-factor/second/"
SOURCES = {
    "pair.cpp": "aa2239189d3953357120945bfd5eff3ae807185ed1a03112618343c1c43f584b",
    "pair.py": "8703053b1873fafd22fba2d99651fe7355b322d8fe82940c5476d4b32c626101",
    "second.py": "1a3845381153e0979534b5b65a519a38658c97813753b1e9449744e00dba58bb",
}
SUM_REV = "e46d1547afedae61b74869bd8df9ef3cedc75210"
SUM_BASE = f"https://raw.githubusercontent.com/jjoshua2/open-problems/{SUM_REV}/research/spin-phase-map/sum2/"
SUM_SOURCES = {"sum.cpp": "d7fb934aaac3834b34bde789aced0e7a32a30591d97c8140e2e3c2619007abfc",
               "fast.cpp": "e4211e667a04e91631a4863fbee601ec745f43ac52c0962d3634a0fb32fefe9a"}


def summed_sampler(code, cell, params):
    # PR 344 uses the projected sum over eight transformations, with a shared energy factor.
    lib = ctypes.CDLL(str(code / "libsum.so"))
    i, d = ctypes.c_int, ctypes.c_double
    ip = np.ctypeslib.ndpointer(np.int32, flags="C")
    dp = np.ctypeslib.ndpointer(np.float64, flags="C")
    lib.setup.restype = lib.sample.restype = None
    lib.setup.argtypes = [i, i, ip, ip, dp, dp, dp, i, ip]
    lib.sample.argtypes = [i, d, d, i, ctypes.c_long, i, i, i, i, ip, dp, ip, dp, ctypes.c_void_p]
    transforms = np.ascontiguousarray(params["G"], np.int32)
    factor = np.array([float(params[k]) for k in "tmqswk"])
    lib.setup(cell.N, len(cell.bi), cell.bi, cell.bj, cell.J, cell.f, factor, len(transforms), transforms)

    def sample_sum(x, seed, keep, burn):
        x = np.array(x, np.int32)
        data = np.empty((len(x), keep, 5))
        retained = np.empty((len(x), keep, cell.N), np.int32)
        acc = np.empty(len(x))
        lib.sample(1, .2, 0., len(x), seed, burn, keep, 1, 1, x, data, retained, acc, None)
        return data, acc, retained
    return sample_sum


def error_estimates(energies):
    """Compare chain-level and nonoverlapping block errors without mixing chains."""
    x = np.asarray(energies, dtype=float)
    if x.ndim != 2 or x.shape[0] < 2 or x.shape[1] < 2 or not np.isfinite(x).all():
        raise ValueError("Expected finite energies for at least two chains and two draws")
    m, draws = x.shape
    means = x.mean(axis=1)
    between = float(means.std(ddof=1) / np.sqrt(m))
    errors = {}
    for width in (1, 4, 8, 16, 32, 64, 128, 256, 512, 1024):
        if draws % width or draws < 2 * width:
            continue
        batches = x.reshape(m, draws // width, width).mean(axis=-1)
        errors[str(width)] = float(batches.std(ddof=1) / np.sqrt(batches.size))
    return dict(energy_per_site=float(means.mean()), chain_means=means.tolist(),
                se_between_chains=between, se_by_block_size=errors,
                sensitivity_scale=max(between, *errors.values()))


def sample(row, inputs, code, out, first_seed=None, per_chain=None, *, burn=4096, profile=False):
    if burn not in (16, 4096):
        raise ValueError("Unexpected number of sweeps")
    sys.path.insert(0, str(code.resolve()))
    import pair
    import second

    n = int(row["pr"])
    with np.load(inputs / "params.npz", allow_pickle=False) as z:
        params = dict(z)
    size = int(json.loads((inputs / "instance.json").read_text())["n_sites"])
    if n == 183:
        matrix = np.zeros((size, size))
        bonds = params["bonds"].astype(int)
        matrix[bonds[:, 0], bonds[:, 1]] = 1
        matrix = matrix + matrix.T
        t = pair.factor(*[float(params[k]) for k in ("t", "m", "q")])
        chains, keep = 16, 4096
    else:
        matrix = params["K"]
        t = [float(params[k]) for k in ("t", "m", "q", "s", "w")] + [0., 0., float(params["k"])]
        chains, keep = (8, 512) if n in (245, 246, 325) else (4, 256)
    if matrix.shape != (size, size) or not np.array_equal(matrix, matrix.T) or matrix.diagonal().any():
        raise ValueError("Invalid coupling matrix")
    i, j = np.nonzero(np.triu(matrix, 1))
    cell = pair.Cell(size, list(zip(i, j)), matrix[i, j], params["f"])
    near = second.near(cell, -1)
    base = 60901100 + n if first_seed is None else first_seed
    if per_chain is not None:
        keep = per_chain
    if profile:
        chains, keep = 16, 512
    plan = dict(diagnostic_only=True, pr=n, first_seed=base, second_seed=base+1, chains=chains,
                sweeps=burn, keep=keep, state=row["state_sha256"], checkpoint=row["weights_sha256"],
                instance=row["instance_sha256"], sampler=REV, library_sha256=recheck.digest(code / "libpair.so"))
    if n == 344:
        run_sum = summed_sampler(code, cell, params)
        plan.update(sum_revision=SUM_REV, sum_sha256=recheck.digest(code / "libsum.so"))
    (out / "plan.json").write_text(json.dumps(plan, indent=2) + "\n")
    parts = []
    for block in range(2):
        seed = base + block
        x = cell.start(chains // 2, seed)
        if n == 183:
            _, data, acceptance, x = cell.run(x, t, seed, burn, keep, 1)
        elif n == 344:
            data, acceptance, x = run_sum(x, seed, keep, burn)
        else:
            _, data, acceptance, x = second.run2(cell, near, x, t, seed, burn, keep, 1)
        e = data[..., -1] / size
        # Retain and report stuck chains even if the short diagnostic accepts no moves.
        if (not np.isfinite(e).all() or not np.isfinite(acceptance).all() or x.sum(-1).any()
                or (acceptance < 0).any() or (acceptance > 1).any()
                or (burn == 4096 and (acceptance == 0).any())):
            raise ValueError("Invalid chain or local energy")
        # NetKet and the verifier use Pauli totals, four times the spin-dot-spin total.
        np.savez_compressed(out / f"b{block}.npz", x=x, eloc=e*size*4, acc=acceptance)
        parts.append(e)
    return dict(plan, **error_estimates(np.concatenate(parts)))


def contrast(short, long, draws=64, offset=0):
    """Same starts and seeds. Compare equal-length windows using the chains as units."""
    if offset < 0 or draws < 2:
        raise ValueError("Invalid spin window")
    def window(folder, start):
        parts, runs = [], []
        for block in range(2):
            with np.load(folder / f"b{block}.npz", allow_pickle=False) as z:
                parts.append(z["eloc"][:, start:start+draws] / (4 * z["x"].shape[-1]))
                x = z["x"][:, start:start+draws]
                if x.shape[:2] != parts[-1].shape:
                    raise ValueError("Missing configurations for warm-up contrast")
                # Consecutive sampled configurations, not attempted Metropolis moves.
                changed = np.any(x[:, 1:] != x[:, :1], axis=2)
                runs.extend(np.where(changed.any(axis=1), changed.argmax(axis=1) + 1, draws).tolist())
        return np.concatenate(parts), runs
    (a, first), (b, last) = window(short, offset), window(long, 0)
    if (a.shape != b.shape or a.shape[0] < 2 or a.shape[1] != draws
            or not np.isfinite(a).all() or not np.isfinite(b).all()):
        raise ValueError("Expected equal finite spin windows")
    differences = (a - b).mean(axis=1)
    return dict(draws_per_chain=draws, chains=len(a), short_mean=float(a.mean()),
                long_mean=float(b.mean()), short_minus_long=float(differences.mean()),
                chain_differences=differences.tolist(),
                short_initial_run=first, long_initial_run=last,
                paired_se=float(differences.std(ddof=1) / np.sqrt(len(a))))


def check_energies(out, locations, energies, ref, revision):
    """Preserve failed endpoint checks, including the draw within each chain."""
    actual, ref = np.asarray(energies), np.asarray(ref)
    if actual.shape != ref.shape or ref.shape != (len(locations),) or not len(locations):
        raise ValueError("Missing or misaligned endpoints")
    if not np.isfinite(ref).all() or not np.isfinite(actual).all():
        raise ValueError("Non-finite endpoint")
    tol = dict(rtol=1e-7, atol=1e-7, equal_nan=False)
    bad = np.flatnonzero(~np.isclose(actual, ref, **tol))
    result = dict(n=len(ref), verifier=revision, max_abs_total=float(np.max(abs(ref - actual))))
    if len(bad):
        failed = dict(result, diagnostic_only=True, claim_ready=False, passed=False,
                      tolerance=tol, outside=[
                          dict(index=int(i), chain=int(locations[i][0]), draw=int(locations[i][1]),
                               sampler_total=float(actual[i]), reference_real=float(ref[i].real),
                               reference_imag=float(ref[i].imag)) for i in bad])
        (out / "failed-endpoints.json").write_text(json.dumps(failed, indent=2, allow_nan=False) + "\n")
        np.testing.assert_allclose(actual, ref, **tol)
        raise ValueError("Endpoint check failed")
    return result


def compare(out, sources, profile=False):
    # Evaluate the first and last retained state of every chain using the independent operator.
    sys.path.insert(0, str(recheck.ROOT))
    import verify
    revision = verify.bundle_revision()
    sys.path.insert(0, str(verify.BUNDLE))
    import jax
    jax.config.update("jax_enable_x64", True)
    from qrec_verify import external as EX, score as SC, hamiltonians as Hm

    x, energies, locations = [], [], []
    chain = 0
    for b in range(2):
        with np.load(out / f"b{b}.npz", allow_pickle=False) as z:
            samples, e = z["x"], z["eloc"]
            for states, values in zip(samples, e):
                indices = [0, len(values) - 1]
                if profile:
                    # Include the first and last of each early window and
                    # the most extreme draw of each chain in either series.
                    if out.name == "short":
                        indices += [i for i in range(len(values)) if i % 64 in (0, 63)]
                    indices.append(int(np.argmax(abs(values - values.mean()))))
                pick = sorted(set(indices))
                locations.extend((chain, j) for j in pick)
                chain += 1
                x.extend(states[pick])
                energies.extend(values[pick])
    inst = json.loads(Path(sources[1]).read_text())
    state = EX.load_state(sources[3], sources[5], inst, read_only=[str(out)])
    try:
        system = Hm.build(inst)
        ref = np.concatenate([SC.generic_local_energy(system, state.model, state.variables,
                                                     np.array(x[i:i+8], np.int8), 64)
                              for i in range(0, len(x), 8)])
    finally:
        state.close()
    return check_energies(out, locations, energies, ref, revision)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pr", type=int)
    p.add_argument("--dir", type=Path, required=True)
    p.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "qmbl-rechecks")
    p.add_argument("--first-seed", type=int, help="use this seed and the next integer for an independent repeat")
    p.add_argument("--keep", type=int, help="retained draws per chain after the fixed 4096 sweeps")
    p.add_argument("--compare-short", action="store_true",
                   help="also compare the first 64 draws after 16 and 4096 sweeps, using matched seeds")
    p.add_argument("--profile", action="store_true",
                   help="16 chains, 512 draws each. Compare eight early windows against one late window.")
    a = p.parse_args()
    if a.profile:
        if a.keep is not None:
            p.error("--profile fixes retention at 512 per chain")
        a.compare_short = True
    if a.compare_short and a.keep is not None and a.keep < 64:
        p.error("--compare-short requires at least 64 retained draws")
    if a.first_seed is not None and not 0 <= a.first_seed < 2**31 - 1:
        p.error("Choose a nonnegative starting seed with both seeds in signed 32-bit range")
    if a.keep is not None and not 2 <= a.keep < 2**31:
        p.error("At least two retained draws per chain are required")
    with recheck.TABLE.open(newline="") as f:
        rows = {int(r["pr"]): r for r in csv.DictReader(f)}
    if a.pr not in rows or rows[a.pr]["category"] != "spin-short-burn":
        p.error("Only the archived projected-pair spin states are supported")
    row = rows[a.pr]
    out = a.dir.resolve()
    out.mkdir(parents=True, exist_ok=False)
    inputs = a.cache / str(a.pr) / row["weights_sha256"]
    sources = recheck.inputs(row, inputs)
    code = out / "code"
    code.mkdir()
    for f, sha in SOURCES.items():
        shutil.copyfile(recheck.materialize(a.cache / "sources" / REV, f, BASE + f, sha), code / f)
    subprocess.run(["g++", "-std=c++17", "-O3", "-march=native", "-fPIC", "-shared",
                    "-o", "libpair.so", "pair.cpp"], cwd=code, check=True)
    if a.pr == 344:
        for f, sha in SUM_SOURCES.items():
            shutil.copyfile(recheck.materialize(a.cache / "sources" / SUM_REV, f, SUM_BASE + f, sha), code / f)
        subprocess.run(["g++", "-std=c++17", "-O3", "-march=native", "-fPIC", "-shared",
                        "-o", "libsum.so", "sum.cpp"], cwd=code, check=True)
    result = sample(row, inputs, code, out, a.first_seed, a.keep, profile=a.profile)
    result["local_energy_check"] = compare(out, sources, a.profile)
    if a.compare_short:
        short = out / "short"
        short.mkdir()
        sample(row, inputs, code, short, a.first_seed, 64, burn=16, profile=a.profile)
        result["warmup_contrast"] = contrast(short, out)
        result["short_local_energy_check"] = compare(short, sources, a.profile)
        if a.profile:
            result["profile"] = [dict(discard=16+i, reference_discard=4096,
                                      **contrast(short, out, offset=i)) for i in range(0, 512, 64)]
    print(json.dumps(result, indent=2, allow_nan=False))
    (out / "diagnostic.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
