"""Low-memory diagnostic regression tests. Full verifier dependencies are optional."""
import csv
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recheck


@unittest.skipUnless(importlib.util.find_spec("numpy"), "requires numpy")
class TraceTests(unittest.TestCase):
    def test_both_fcc_caps_and_the_large_cap_control(self):
        import fcc_cap_check as fcc
        import numpy as np
        folder = recheck.Q04.parent
        pins = json.loads(recheck.check(folder / "fcc_inputs.json", fcc.PINS).read_text())
        results = json.loads((folder / "fcc_checks.json").read_text())
        with (folder / "latest_entries.csv").open(newline="") as f:
            rows = {int(r["pr"]): r for r in csv.DictReader(f)}
        self.assertEqual(set(results), {"543", "544"})
        for n, source in fcc.NAMES.items():
            d = results[str(n)]
            self.assertEqual((d["pr"], d["cap"], d["seed"]), (n, 2., 6126300 + n))
            self.assertTrue(d["passed"] and d["diagnostic_only"])
            self.assertFalse(d["claim_ready"])
            self.assertEqual(d["verifier"], recheck.PAIR_REVISION)
            self.assertEqual(d["sources"], {k: v[1] for k, v in pins[str(n)].items()})
            self.assertIn(source, d["sources"])
            self.assertEqual(rows[n]["weights_sha256"], d["sources"]["params.npz"])
            self.assertEqual(d["kinetic_indices"], list(range(6)))
            for key in ("max_grad_errors", "max_log_errors", "control_log_errors",
                        "kinetic_total", "reference_kinetic_total", "cap_1e8_minus_reference",
                        "reference_logabs"):
                self.assertEqual(len(d[key]), 6)
                self.assertTrue(np.isfinite(d[key]).all())
            for key in ("max_grad_errors", "max_log_errors", "control_log_errors"):
                self.assertLessEqual(max(map(abs, d[key])), 1e-7)
            self.assertGreater(np.ptp(d["cap_1e8_minus_reference"]), 1.)
            np.testing.assert_allclose(d["kinetic_total"], d["reference_kinetic_total"],
                                       atol=1e-7, rtol=1e-7)

    def test_pins_match_exact_state_source(self):
        import kinetic_trace as trace
        with recheck.TABLE.open(newline="") as f:
            rows = {int(r["pr"]): r["state_sha256"] for r in csv.DictReader(f)}
        with recheck.PREVIOUS.open(newline="") as f:
            rows.update({int(r["pr"]): r["state_sha256"] for r in csv.DictReader(f)})
        for n, sha in trace.PINS.items():
            self.assertEqual(sha, rows[n])
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "changed.py"
            p.write_text("raise RuntimeError('should not execute')\n")
            with self.assertRaises(ValueError):
                trace.reviewed_build(98, p)

    @unittest.skipUnless(importlib.util.find_spec("jax"), "requires JAX")
    def test_implicit_inverse_against_full_hessian(self):
        import jax
        import jax.numpy as jnp
        import numpy as np
        import kinetic_trace as trace

        jax.config.update("jax_enable_x64", True)
        L = 2.5
        forward = jnp.sinh

        @jax.custom_jvp
        def recover(x):
            return jnp.arcsinh(x)

        @recover.defjvp
        def derivative(primals, tangents):
            q = recover(primals[0])
            return q, jnp.linalg.solve(jax.jacfwd(forward)(q), tangents[0])

        def apply(p, y):
            q = jax.vmap(recover)(y / L)
            value = -p * jnp.sum(q * q, axis=1) + 0.1 * jnp.sum(q * y, axis=1)
            return jnp.ones_like(value), value

        def plain(y):
            q = jnp.arcsinh(y / L)
            return -0.7 * (q @ q) + 0.1 * (q @ y)

        xs = np.array([[0.3, -0.1, 1.1], [-1., 2., 3.]])
        def expected(y):
            return -0.5 * (jnp.trace(jax.hessian(plain)(y)) + jnp.sum(jax.grad(plain)(y) ** 2))
        exact = np.array([expected(y) for y in xs])
        np.testing.assert_allclose(trace.inverse_flow(apply, 0.7, xs), exact, rtol=1e-11, atol=1e-11)
        np.testing.assert_allclose(trace.direct(apply, 0.7, xs), exact, rtol=1e-11, atol=1e-11)


if __name__ == "__main__":
    unittest.main()
