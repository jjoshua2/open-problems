import unittest
import numpy as np
from shifted import laplacian_kinetic


class SignedChecks(unittest.TestCase):
    def test_signed_node_and_order(self):
        # Linear wavefunction, so the kinetic energy stays zero on either side of the node.
        x = np.array([[.002, .5], [-.002, -.7], [1., 2.]])
        def evaluate(rows):
            self.assertLessEqual(len(rows), 4)
            return np.log(abs(rows[:, 0])), np.sign(rows[:, 0])
        for batch in (2, 3, 4, 5):
            np.testing.assert_allclose(laplacian_kinetic(x, evaluate, .01, batch=batch), 0, atol=1e-9)

    def test_quadratic(self):
        x = np.arange(21, dtype=float).reshape(7, 3)/17
        def evaluate(rows):
            return np.log1p((rows**2).sum(1)), np.ones(len(rows))
        np.testing.assert_allclose(laplacian_kinetic(x, evaluate, .01, batch=8),
                                   -3/(1+(x*x).sum(1)), atol=1e-10, rtol=0)

    def test_fail_closed(self):
        x = np.ones((2, 4))
        for sig in [np.zeros(2), np.ones(2)*1j, np.ones(3), np.full(2, np.nan)]:
            with self.assertRaises(ValueError):
                laplacian_kinetic(x, lambda y: (np.zeros(2), sig), .01)
        with self.assertRaises(ValueError):
            laplacian_kinetic(x, lambda y: (np.zeros(len(y)), np.ones(len(y))), 1e-20)
        with self.assertRaises(ValueError):
            laplacian_kinetic(x, lambda y: (np.zeros(len(y), np.float32), np.ones(len(y))), .01)


if __name__ == "__main__":
    unittest.main()
