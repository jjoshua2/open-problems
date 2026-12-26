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

    def sample_sum(x, seed, keep):
        x = np.array(x, np.int32)
        data = np.empty((len(x), keep, 5))
        retained = np.empty((len(x), keep, cell.N), np.int32)
        acc = np.empty(len(x))
        lib.sample(1, .2, 0., len(x), seed, 4096, keep, 1, 1, x, data, retained, acc, None)
        return data, acc, retained
    return sample_sum


def sample(row, inputs, code, out):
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
    base = 60901100 + n
    plan = dict(diagnostic_only=True, pr=n, first_seed=base, second_seed=base+1, chains=chains,
                sweeps=4096, keep=keep, state=row["state_sha256"], checkpoint=row["weights_sha256"],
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
            _, data, acceptance, x = cell.run(x, t, seed, 4096, keep, 1)
        elif n == 344:
            data, acceptance, x = run_sum(x, seed, keep)
        else:
            _, data, acceptance, x = second.run2(cell, near, x, t, seed, 4096, keep, 1)
        e = data[..., -1] / size
        if not np.isfinite(e).all() or not (acceptance > 0).all() or x.sum(-1).any():
            raise ValueError("Invalid chain or local energy")
        # NetKet and the verifier use Pauli totals, four times the spin-dot-spin total.
        np.savez_compressed(out / f"b{block}.npz", x=x, eloc=e*size*4, acc=acceptance)
        parts.append(e)
    means = np.concatenate(parts).mean(axis=1)
    return dict(plan, energy_per_site=float(means.mean()), chain_means=means.tolist(),
                se_between_chains=float(means.std(ddof=1) / np.sqrt(chains)))


def compare(out, sources):
    # Evaluate the first and last retained state of every chain using the independent operator.
    sys.path.insert(0, str(recheck.ROOT))
    import verify
    revision = verify.bundle_revision()
    sys.path.insert(0, str(verify.BUNDLE))
    import jax
    jax.config.update("jax_enable_x64", True)
    from qrec_verify import external as EX, score as SC, hamiltonians as Hm

    x, energies = [], []
    for b in range(2):
        with np.load(out / f"b{b}.npz", allow_pickle=False) as z:
            x.extend(z["x"][:, [0, -1]].reshape(-1, z["x"].shape[-1]))
            energies.extend(z["eloc"][:, [0, -1]].ravel())
    inst = json.loads(Path(sources[1]).read_text())
    state = EX.load_state(sources[3], sources[5], inst, read_only=[str(out)])
    try:
        ref = SC.generic_local_energy(Hm.build(inst), state.model, state.variables, np.array(x, np.int8), 64)
    finally:
        state.close()
    np.testing.assert_allclose(energies, ref, rtol=1e-7, atol=1e-7, equal_nan=False)
    return dict(n=len(x), verifier=revision, max_abs_total=float(np.max(abs(ref - energies))))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pr", type=int)
    p.add_argument("--dir", type=Path, required=True)
    p.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "qmbl-rechecks")
    a = p.parse_args()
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
    result = sample(row, inputs, code, out)
    result["local_energy_check"] = compare(out, sources)
    print(json.dumps(result, indent=2))
    (out / "diagnostic.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
