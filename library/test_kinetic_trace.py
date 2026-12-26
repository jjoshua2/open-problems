"""Low-memory diagnostic regression tests. Full verifier dependencies are optional."""
import csv
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recheck


@unittest.skipUnless(importlib.util.find_spec("numpy"), "requires numpy")
class TraceTests(unittest.TestCase):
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
