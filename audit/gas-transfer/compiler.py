"""Compare FCC builds in isolated processes. No training, chain reuse or scoring."""

import ctypes
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import numpy as np
import engine
from states30 import load, root
from probe136 import observations

src = root / "train/engine.cpp"
so = root / "train/libgas3d-strict.so"
here = Path(__file__).resolve()
common = "-march=native -fopenmp -shared -fPIC -DDIM=3 -DREAL=double"
old = "-O3 -ffast-math"
matrix = {
    "old": old,
    "alias": old + " -fno-strict-aliasing",
    "no_fast": "-O3",
    "both": "-O3 -fno-strict-aliasing",
    "o2": "-O2 -ffast-math",
    "o2_alias": "-O2 -ffast-math -fno-strict-aliasing",
    "o2_no_fast": "-O2",
    "o2_both": "-O2 -fno-strict-aliasing",
    "no_unsafe": old + " -fno-unsafe-math-optimizations",
    "no_vector": old + " -fno-tree-vectorize",
    "no_slp": old + " -fno-tree-slp-vectorize",
    "no_loop_vector": old + " -fno-tree-loop-vectorize",
    "no_unique": old + " -fno-gnu-unique",
    "arch_v3": old + " -march=x86-64-v3",
}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def evaluate(name):
    I, models = load(30)
    p = models["parent"]
    if name != "reference":

        def from_file(dim, real):
            assert dim == 3 and real == "double"
            lib = ctypes.CDLL(str(Path(name + ".so").resolve()))
            lib.net_new.restype = ctypes.c_void_p
            lib.net_sample.restype = ctypes.c_double
            return lib

        engine.library = from_file
    E = engine.Engine(I, p, "double")
    if name == "reference":
        rng = np.random.default_rng(106401)
        y = rng.random((8, 136, 3)) * E.cell.box * 30
        y[0] = E.sample(p, y[0].reshape(1, -1), 1.0, 24, 3519, drift=0)[0].reshape(136, 3)
        y[2] = y[0]
        y[2, 1] = y[2, 0] + 30 * np.array([0.23, 0.27, 0.09])
        x = y.reshape(8, -1)
        guard = json.loads(Path("check-parent.json").read_text())
        assert sha(x[:3].tobytes()) == guard["positions_sha256"]
        assert guard["rs"] == 30 and np.all(
            np.abs(guard["errors"]["parent"]) < [1e-6, 1e-6, 1e-4, 1e-4, 1e-4, 1e-4]
        )
        np.save("points.npy", x)
    x = np.load("points.npy", allow_pickle=False)
    np.savez(name + ".npz", **observations(E, p, x))


def measure():
    assert (
        sha(src.read_bytes())
        == "4195807482e18c7e233cbfcdb8e38ba9b37979ff1556c74f3c2e5c2a10731cb1"
    )
    assert os.environ["OMP_NUM_THREADS"] == "1"

    def cpu():
        r = resource.getrusage(resource.RUSAGE_CHILDREN)
        return r.ru_utime + r.ru_stime

    start = time.monotonic()

    def run(name):
        subprocess.run([sys.executable, str(here), name], check=True)
        return dict(np.load(name + ".npz", allow_pickle=False))

    ref = run("reference")
    assert np.isfinite(ref["log"]).all() and (abs(ref["sign"]) == 1).all()
    for field in ("drift", "energy"):
        np.testing.assert_array_equal(ref["sign"][:3], ref[field + "_sign"])
        np.testing.assert_allclose(ref["log"][:3], ref[field + "_log"], atol=1e-7, rtol=0)
    d = dict(
        common=common,
        reference=sha(so.read_bytes()),
        positions=sha(np.load("points.npy").tobytes()),
        source=sha(src.read_bytes()),
        gcc=subprocess.check_output(["g++", "--version"], text=True).splitlines()[0],
        cpu=next(
            l.split(":", 1)[1].strip()
            for l in Path("/proc/cpuinfo").read_text().splitlines()
            if l.startswith("model name")
        ),
        results={},
    )
    for name, opt in matrix.items():
        assert cpu() < 3400
        lib = Path(name + ".so")
        subprocess.run(
            ["g++", *common.split(), *opt.split(), str(src), "-o", str(lib)], check=True
        )
        got = run(name)
        delta = {k: got[k] - ref[k] for k in ref}
        assert all(np.isfinite(x).all() for x in delta.values())
        gap = delta["log"]
        result = dict(
            flags=opt,
            binary=sha(lib.read_bytes()),
            log_changes=gap.tolist(),
            relative_max=float(np.ptp(gap)),
            sign_errors=sum(
                int(np.count_nonzero(v)) for k, v in delta.items() if k.endswith("sign")
            ),
            max_abs={
                k: float(abs(v).max()) for k, v in delta.items() if not k.endswith("sign")
            },
        )
        print(
            name,
            result["relative_max"],
            result["max_abs"]["gradient"],
            result["max_abs"]["energy"],
            round(cpu(), 2),
            flush=True,
        )
        d["results"][name] = result
        d.update(seconds=time.monotonic() - start, child_cpu_seconds=cpu())
        Path("compiler.json").write_text(json.dumps(d, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        measure()
    elif sys.argv[1] == "reference" or sys.argv[1] in matrix:
        evaluate(sys.argv[1])
    else:
        raise SystemExit("unknown build")
