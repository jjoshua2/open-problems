"""Run from the archived compact banks, without the native engines."""

from contextlib import chdir
from pathlib import Path
import json
import unittest
import numpy as np
from exchange import accept, swap
from hamiltonian import trajectory, reverse_check
from spin_count import count
from ratio_report import signed, data, balance
from trajectory_report import data as trajectory_data
from parent_report import loadbank, controls
from frozen import terms

ROOT = Path(__file__).resolve().parent


class Gaussian:
    def run(self, p, x, level):
        # Product target proportional to exp(-|x|^2/2).
        assert level == 1
        return -np.square(x).sum(1) / 4, np.ones(len(x)), -x / 2, None


class Mechanics(unittest.TestCase):
    def test_exchange_balance(self):
        x = np.arange(24).reshape(2, 12)
        a, b = np.array([0, 1]), np.array([3, 2])
        y = swap(x, a, b)
        np.testing.assert_array_equal(y[0, :3], x[0, -3:])
        np.testing.assert_array_equal(x, swap(y, a, b))
        old = np.array([-0.3, -0.7])
        new = old[::-1]
        forward = np.exp(2 * old) * np.minimum(1, np.exp(2 * (new - old)))
        np.testing.assert_allclose(forward, forward[::-1])
        np.testing.assert_array_equal(
            accept(old, new, np.array([-0.7, -0.01])), [False, True]
        )
        with self.assertRaises(ValueError):
            accept(0, np.nan, 0)

    def test_sign_and_scale(self):
        a = np.array([[1.0, 1.0, 1.0, -1.0], [1.0, -1.0, 1.0, -1.0]])
        r = signed(a)
        self.assertLess(r[0], 0)
        self.assertEqual(r[0], -r[1])
        d = balance(np.zeros((4, 3)), np.tile([1.0, 2.0, 3.0], (4, 1)))
        self.assertAlmostEqual(d["se"], 1 / np.sqrt(3))

    def test_centring(self):
        box = np.array([10.0, 10.0, 10.0])
        points = np.array([[0, 0, 0], [0, 5, 5], [5, 0, 5], [5, 5, 0]])
        # One same-spin pair across a centred face, then one unlike across the box.
        X = np.array([[0, 0, 0, 5, 5, 1, 2, 2, 2], [0, 0, 0, 2, 2, 2, 0, 0, 9]])
        np.testing.assert_array_equal(count(30 * X, box, points, 2), [-1, 1])

    def test_leapfrog(self):
        rng = np.random.default_rng(147)
        x, v = rng.normal(size=(2, 6, 18))
        h = rng.uniform(0.1, 0.5, (6, 1))
        self.assertLess(reverse_check(Gaussian(), None, x, v, h).max(), 1e-11)
        y, w, _, _, a = trajectory(Gaussian(), None, x, v, h)
        np.testing.assert_allclose(
            a, (x * x + v * v - y * y - w * w).sum(1) / 2, rtol=0, atol=1e-13
        )
        # Reversible, volume-preserving map with momentum flip.
        f = lambda pair: np.array(
            trajectory(Gaussian(), None, *pair.reshape(2, 1, 1), 0.37)[:2]
        ).ravel()
        jac = np.stack([f(b) for b in np.eye(2)])
        self.assertAlmostEqual(abs(np.linalg.det(jac)), 1.0)


class Archives(unittest.TestCase):
    def test_bcc_delete_all(self):
        with chdir(ROOT / "bcc"):
            b = json.loads(Path("parent.json").read_text())
            r, s, q, _ = loadbank()
            c = controls()
            self.assertEqual(r.shape, (2, 512, 64, 4))
            p, u = r
            weights = np.exp(2 * (u[:, :, 1] - p[:, :, 1]))

            def gain(idx):
                return p[:, :, 0][:, idx].mean() - np.average(
                    u[:, :, 0][:, idx], weights=weights[:, idx]
                )

            self.assertAlmostEqual(
                gain(slice(None)), b["controls"]["raw"]["value"], places=8
            )
            for i, (mu, se) in enumerate(b["robustness"]["raw"]["deletions"]):
                self.assertAlmostEqual(gain(np.arange(64) != i), mu, places=8)
                self.assertGreater(se, 0)
            _, inf, z = terms(p, u, s, -1, c["scale"])
            adj = inf - z["hermitian"] * c["coefficients"]["hermitian"]
            idx = np.unique(
                [abs(v - v.mean()).argmax() for v in (inf, adj, q[3::4, :, 0])]
            )
            np.testing.assert_array_equal(np.load("extreme.npz")["index"], idx)
            self.assertEqual(b["passed"], all(b["gates"].values()))

    def test_exchange(self):
        with chdir(ROOT / "fcc"):
            _, f, _, _, sw = data()
            self.assertEqual(sw.shape, (160, 8, 24, 6))
            a, b, u, k = sw[:, :, :, 2:].transpose(3, 0, 1, 2)
            np.testing.assert_array_equal(
                k, np.exp(u) < np.minimum(1, np.exp(2 * (b - a)))
            )
            self.assertEqual(np.unique(k).size, 2)
            self.check_sample(f, "")

    def test_trajectory(self):
        with chdir(ROOT / "fcc"):
            h, f, _, _, draws, _ = trajectory_data()
            a = draws[:, :, 3]
            np.testing.assert_array_equal(
                draws[:, :, 5], np.exp(draws[:, :, 4]) < np.exp(np.minimum(a, 0))
            )
            self.assertLess(h["errors"].max(), 1e-6)
            self.check_sample(f, "trajectory-")

    def test_opposed(self):
        from long_report import data as long_data

        with chdir(ROOT / "fcc"):
            a, f, _, _, hashes = long_data()
            self.assertEqual(len(hashes), 17)
            self.assertEqual(f[128:].shape, (2048, 8, 4))
            self.assertGreater(a["after"][:4].min(), a["after"][4:].max())
            z = np.load("long-extreme.npz")
            for group, idx in enumerate(z["index"]):
                x = abs(signed(f[128:]) - 1)
                self.assertEqual(idx % 8 // 4, group)
                self.assertEqual(x.ravel()[idx], np.split(x, 2, axis=1)[group].max())
            self.assertTrue(json.loads(Path("long-stress.json").read_text())["passed"])

    def check_sample(self, f, prefix):
        idx = abs(signed(f) - 1).reshape(2, -1).argmax(1)
        np.testing.assert_array_equal(np.load(prefix + "extreme.npz")["index"], idx)
        self.assertTrue(json.loads(Path(prefix + "stress.json").read_text())["passed"])


if __name__ == "__main__":
    unittest.main()
