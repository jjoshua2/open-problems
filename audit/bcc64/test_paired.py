"""Small exact checks of the signed ratio and the chain error calculation."""

import unittest

import numpy as np
from report import estimate, paired
from sensitivity import influence


class TestPaired(unittest.TestCase):
    def test_signed_cross_term_cancels(self):
        # 4 sites with a uniform parent, equal counts and a real symmetric H.
        h = np.array([[1.0, -1, 0.5, 0], [-1, 2, 3, 1], [0.5, 3, 5, -0.5], [0, 1, -0.5, 2]])
        p = np.array([[1.0, 1, 1, 1], [0.7, -0.1, 0.2, 1.2], [0.8, 1.1, 1.1, 0.6]])
        l = np.log(np.abs(p))
        l[1] += 1000  # normalization cancels even for a large gauge shift
        s = np.sign(p)
        e = (p @ h) / p
        values = (p * (p @ h)).sum(1) / (p**2).sum(1)
        r = paired(e[:, :, None], l[:, :, None], e[:, :, None], s[:, :, None])
        d = np.array(r["delta"])
        np.testing.assert_allclose(d[:, 2], 0, atol=1e-12)
        for j in [0, 1]:
            np.testing.assert_allclose(d[:, j], values - values[0], atol=1e-12)
        np.testing.assert_allclose(
            np.array(r["vs_refit"])[:, 0], values - values[1], atol=1e-12
        )

    def test_reverse_orientation(self):
        # Exact counts proportional to the new state's squared amplitudes.
        # Sampling the trial and reweighting the parent measures parent - trial.
        h = np.array([[2.0, -1.0, 0.4], [-1.0, 2.0, 1.0], [0.4, 1.0, 0.0]])
        trial = np.array([1.0, -2.0, 3.0])
        old = np.array([2.0, 1.0, -1.0])
        p = np.stack([trial, old])
        ix = np.repeat(np.arange(3), (trial**2).astype(int))
        e = ((p @ h) / p)[:, ix, None]
        l = np.log(abs(p))[:, ix, None]
        s = np.sign(p / trial)[:, ix, None]
        gain = old @ h @ old / (old @ old) - trial @ h @ trial / (trial @ trial)
        d = paired(e, l, e, s)
        np.testing.assert_allclose(d["delta"][1][:3], [gain, gain, 0.0], atol=1e-12)

    def test_influence(self):
        # Duplicating a row gives it extra mass 1/(n+1). Compare the differential
        # with a small, exactly calculated change of the empirical distribution.
        rng = np.random.default_rng(8)
        e, l = rng.normal(size=(2, 3, 4, 12))
        signs = np.sign(l)
        signs[0] = 1
        l *= 0.2
        expected = np.stack(influence(e, l, signs), axis=1)[:, :, 1, 3]
        n = 2000 * e[0].size

        def extra(x):
            a = np.tile(x.reshape(len(x), 1, -1), (1, 1, 2000))
            return np.concatenate([a, x[:, 1:2, 3:4]], axis=-1)

        base = estimate(e, l, e, signs)
        changed = estimate(extra(e), extra(l), extra(e), extra(signs))
        np.testing.assert_allclose(
            (n + 1) * (changed - base)[:, :2], expected, rtol=1e-4, atol=1e-9
        )

    def test_whole_chains(self):
        a = np.random.default_rng(17).normal(size=(2, 12, 10))
        v = paired(a, a * 0.01, a, np.ones_like(a))
        b = np.repeat(a, 4, axis=2)
        w = paired(b, b * 0.01, b, np.ones_like(b))
        for key in ("se", "delta", "vs_refit_se"):
            np.testing.assert_allclose(v[key], w[key], atol=1e-12)
        self.assertEqual(v["se"][0][0], 0)


if __name__ == "__main__":
    unittest.main()
