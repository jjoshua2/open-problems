"""Independent checks on the cross-fit, including an entirely excluded chain."""

import unittest

import numpy as np
from analyze import RIDGE, fit, predict


class Controls(unittest.TestCase):
    def test_no_leak(self):
        rng = np.random.default_rng(120)
        data = rng.normal(size=(64, 48, 5))
        data[:, :, 0] += 0.45 * data[:, :, 3]
        ids = np.arange(64)

        def moments(d):
            return d.mean(1), np.einsum("cti,ctj->cij", d, d) / d.shape[1]

        for i in [0, 23, 35, 63]:
            keep = ids[ids != i]
            m, g = moments(data)
            y, b = predict(m, g, keep)
            predictions = []
            for f in range(4):
                tr = data[keep[keep % 4 != f]].reshape(-1, 5)
                test = data[keep[keep % 4 == f]]
                s = tr[:, 1:].std(0)
                z = (tr[:, 1:] - tr[:, 1:].mean(0)) / s
                coef = (
                    np.linalg.solve(
                        z.T @ z + len(tr) * RIDGE * np.eye(4),
                        z.T @ (tr[:, 0] - tr[:, 0].mean()),
                    )
                    / s
                )
                np.testing.assert_allclose(coef, b[f], atol=1e-12)
                predictions.extend((test[:, :, 0] - test[:, :, 1:] @ coef).mean(1))
            self.assertAlmostEqual(np.mean(predictions), y)
            altered = data.copy()
            altered[i] *= 200
            self.assertEqual(predict(*moments(altered), keep)[0], y)
            b0 = fit(m, g, ids)
            b1 = fit(*moments(altered), ids)
            np.testing.assert_array_equal(b0[i % 4], b1[i % 4])

    def test_zero_moment(self):
        rng = np.random.default_rng(733)
        v = rng.normal(size=(64, 80, 2))
        x = np.concatenate([v, -v], axis=1)
        d = np.concatenate([(0.01 + x[:, :, :1]), x], axis=2)
        value, coefs = predict(
            d.mean(1), np.einsum("cti,ctj->cij", d, d) / 160, np.arange(64)
        )
        self.assertAlmostEqual(value, 0.01)
        self.assertTrue((coefs[:, 0] > 0.99).all())


if __name__ == "__main__":
    unittest.main()
