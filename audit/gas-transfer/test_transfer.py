"""Numerical identities independent of the trained checkpoints."""

import unittest
import numpy as np
from fcc_report import solve
from summary30 import compare


class TestTransfer(unittest.TestCase):
    def test_gain_sign_and_interaction(self):
        # Parent, both, amplitude, move. Each local energy is a constant.
        e = np.array([100.0, 94.0, 98.0, 97.0])[:, None, None] * np.ones((1, 5, 8))
        v = compare(e, e * 0, e * 0, np.ones_like(e))
        self.assertEqual(
            [
                v[k]["raw"]
                for k in (
                    "full",
                    "amplitude",
                    "move",
                    "adding_amplitude",
                    "adding_move",
                    "interaction",
                )
            ],
            [6.0, 2.0, 3.0, 3.0, 4.0, 1.0],
        )

    def test_chain_error_and_sign(self):
        rng = np.random.default_rng(890)
        e, l, t = rng.normal(size=(3, 4, 6, 8))
        signs = np.ones_like(e)
        signs[[1, 3], 1, 4] = -1
        a = e, l, t, signs
        v = compare(*a)
        u = compare(*(np.repeat(x, 5, axis=-1) for x in a))
        with_positive = compare(e, l, t, np.ones_like(e))
        for k in ("full", "move", "interaction"):
            self.assertEqual(v[k]["raw"], with_positive[k]["raw"])
            self.assertNotEqual(v[k]["adjusted"], with_positive[k]["adjusted"])
            for j in v[k]:
                self.assertAlmostEqual(v[k][j], u[k][j])

    def test_constant_and_shift(self):
        # Orthonormal columns. The ridge is proportional to the identity here.
        P = np.eye(3)
        H = np.array([[1.0, -1.0, 0.0], [-1.0, 1.0, 0.0], [0.0, 0.0, 3.0]])
        for shift in (-1e4, 0.0, 1e4):
            v = solve(P, H + shift * P, np.array([0.2, 0.4]))
            np.testing.assert_allclose(v, [1.0, 1.0, 0.0], atol=1e-10, rtol=0)

    def test_overlap_and_weight_are_distinct(self):
        from fcc_report import concentration

        c = concentration([1.0, -1.0, 1.0, -1.0])
        self.assertEqual(c["signed_overlap"], 0.0)
        self.assertEqual(c["weight_count"], 4.0)
        self.assertEqual(c["max_share"], 0.25)

    def test_bad_ratio_or_energy_with_correct_gradient(self):
        from probe136 import compare

        ref = dict(log=np.ones(4), gradient=np.ones(4), energy=np.ones(4), sign=np.ones(4))
        self.assertTrue(compare(ref, ref)["passed"])
        for key in ("energy", "sign", "log"):
            got = {**ref, key: ref[key] + np.array([0.0, 1.0, 0.0, 0.0])}
            self.assertFalse(compare(got, ref)["passed"])
        shifted = {**ref, "log": ref["log"] + np.array([0.0, 8e-7, -8e-7, 0.0])}
        self.assertFalse(compare(shifted, ref)["passed"])
        with self.assertRaises(ValueError):
            compare({**ref, "energy": np.full(4, np.nan)}, ref)

    def test_log_laplacian(self):
        from factor import recover, SCALE

        rng = np.random.default_rng(773)
        x = rng.normal(size=(7, 3))
        pot = rng.normal(size=len(x))

        def gaussian(c):
            g = -2 * c * x
            l = -c * (x * x).sum(1)
            y = SCALE * 0.5 * (g * g).sum(1)
            t = SCALE * 3 * c - y
            return np.column_stack([pot + t, l, t, y]), g

        p, _ = gaussian(0.3)
        d, _ = gaussian(0.5)
        f, _ = gaussian(0.6)
        a, g = gaussian(0.4)
        np.testing.assert_allclose(recover(p, f, d, a[:, 1], g), a, atol=1e-9, rtol=0)


if __name__ == "__main__":
    unittest.main()
