"""Independent CPU memory-path test on the frozen 184 benchmark, outside scoring."""

from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import hashlib
import json
import resource
import subprocess
import sys
import time
import jax
import numpy as np
from qrec_verify import continuum as C, rowbatch as RB

expected = {
    "pkg/state.py": "f57904a45547d6970ca49a37ef92b1808339f8e48b7555dfa1fad9712f490e6d",
    "params/h184b_80.npz": "82da68306e82d41947f9e4f2f4afe8d5243ae432ff274d1d288a489d21361dd4",
    "cmp/184b_80.npz": "d2a8a45edf1b2cb469c4c31591871f6dfd2c3a69c15585f83d6b87948e23652c",
}


def memory():
    # A parent v2 limit binds while the leaf is unlimited. Include reclaimable cache.
    with TemporaryDirectory() as t:
        root = Path(t)
        (root / "proc/self").mkdir(parents=True)
        (root / "proc/meminfo").write_text("MemAvailable: 2097152 kB\n")
        (root / "proc/self/cgroup").write_text("0::/outer/leaf\n")
        parent = root / "sys/fs/cgroup/outer"
        (parent / "leaf").mkdir(parents=True)
        (parent / "leaf/memory.max").write_text("max")
        (parent / "memory.max").write_text(str(1 << 30))
        (parent / "memory.current").write_text(str(640 << 20))
        (parent / "memory.stat").write_text(f"inactive_file {128 << 20}\n")
        available = RB.free_memory(root)
        assert available == 512 << 20
        return available


def run():
    root = Path(RB.__file__).resolve().parents[1]
    sha = subprocess.check_output(
        ["git", "-C", str(root), "rev-parse", "HEAD"], text=True
    ).strip()
    assert sha == "02ff2c1d20aae5bf23eedd6d2d99a598130bb5a5"
    for k, v in expected.items():
        assert hashlib.sha256(Path(k).read_bytes()).hexdigest() == v
    sys.path.insert(0, str(Path.cwd()))
    from pkg import state

    jax.config.update("jax_enable_x64", True)
    assert jax.default_backend() == "cpu"
    inst = dict(
        model="HEG3D",
        lattice="fcc",
        n_sites=184,
        boundary="P",
        params=dict(N_up=161, N_dn=23, rs=80, twist="Gamma"),
        instance_id="HEG3D/fcc_184_P_161_23_80",
        rows=[],
    )
    params = dict(np.load("params/h184b_80.npz"))
    inputs = np.load("cmp/184b_80.npz")
    x = inputs["x"][:16]
    assert x.shape == (16, 552)
    fn = jax.jit(C.logpsi_fn(SimpleNamespace(apply=state.build(inst)), params))
    t = time.monotonic()
    base = np.asarray(fn(x))
    assert len(np.unique(base)) == 16 and np.isfinite(base).all()
    budget = memory()
    out = dict(
        verifier=sha,
        fixture=expected,
        jax=jax.__version__,
        free_memory_override=budget,
        seed=184310,
        reference_s=time.monotonic() - t,
        host_initial_free=RB.free_memory(),
        cases=[],
    )

    class Count:
        lower = staticmethod(fn.lower)

        def __call__(self, x):
            calls.append(len(x))
            return fn(x)

    fit = RB.FittingRows(Count())
    ix = np.random.default_rng(184310).permutation(np.tile(np.arange(16), 256))
    with patch.object(RB, "free_memory", return_value=budget):
        for n in (4096, 4095):
            calls = []
            v = x[ix[:n]]
            t = time.monotonic()
            full = fit.need(v)
            compiled = time.monotonic()
            z = np.asarray(fit(v))
            elapsed = time.monotonic() - compiled
            ref = base[ix[:n]]
            assert z.shape == ref.shape and np.isfinite(z).all()
            np.testing.assert_array_equal(
                np.sign(np.cos(z.imag)), np.sign(np.cos(ref.imag))
            )
            err = abs(z - ref).max()
            assert sum(calls) == n and len(calls) > 1 and err < 1e-8
            leaf = max(fit.need(v[:q]) for q in set(calls))
            assert leaf <= budget // 2 and full > budget // 2
            row = dict(
                n=n,
                rows_by_size=dict(Counter(calls)),
                unsplit_xla_bytes=full,
                max_leaf_xla_bytes=leaf,
                compile_full_s=compiled - t,
                split_s=elapsed,
                max_error=err,
                peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            )
            out["cases"].append(row)
            print(row, flush=True)
    out["passed"] = True
    Path("closing.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run()
