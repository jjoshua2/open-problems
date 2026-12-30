"""Regression checks. Only compact archives, the statistical pin and NumPy/SciPy are needed."""

import contextlib
import hashlib
import json
from pathlib import Path
import unittest
import numpy as np
from bounded import old, limits
from order import association, current, group, saved, structure
from robust import curvature, fit_data, huber, archive

root = Path(__file__).resolve().parent


def read(name):
    return json.loads((root / name).read_text())


def independent(reference, other):
    # One column per chain. Recompute from chain sums, excluding each column in turn.
    w = np.exp(2 * (other[:, :, 1] - reference[:, :, 1]))
    u = reference[:, :, 0]
    v = w * other[:, :, 0]
    block = np.stack([u.sum(0), v.sum(0), w.sum(0)])
    n, m = w.shape

    def contrast(a, k):
        return a[0] / (n * k) - a[1] / a[2]

    delta = contrast(block.sum(1), m)
    j = contrast(block.sum(1, keepdims=True) - block, m - 1)
    return [delta, float(np.sqrt((m - 1) / m * np.sum((j - j.mean()) ** 2)))]


class Tests(unittest.TestCase):
    def test_robust_location(self):
        a = np.zeros((24, 3))
        a[:23, 0] = np.arange(23) - 11
        a[23, 0] = 1e6
        u, w = huber(a)
        self.assertLess(abs(u[0]), 1)
        self.assertLess(w[-1], 1e-4)
        np.testing.assert_allclose(u, np.average(a, axis=0, weights=w), atol=1e-8)
        np.testing.assert_array_equal(huber(np.ones_like(a))[0], np.ones(3))

    def test_curvature(self):
        b = dict(np.load(old / "basis.npz"))
        scale, K, eig = curvature(b)
        self.assertLess(eig.min(), 0)
        self.assertGreater(np.linalg.eigvalsh(K + 20 * np.eye(len(scale))).min(), 19.99)
        # Shift energy zero together in H and the parent energies.
        b["H"] += 0.02 * b["P"]
        b["energy"] += 0.02
        np.testing.assert_allclose(K, curvature(b)[1], atol=1e-7, rtol=1e-9)

    def test_correlation(self):
        rng = np.random.default_rng(7)
        x = rng.normal(size=(24, 256))
        y = x * 3 + 100
        for data in [x, x.repeat(4, axis=1)]:
            a = association(data, data * 3 + 100)
            self.assertAlmostEqual(a["effect"], 3 * x.std())
            self.assertAlmostEqual(a["within"], 1)
        self.assertAlmostEqual(group(y)["start_z"], group(x)["start_z"])

    def test_response_identity(self):
        a = np.load(root / "fcc/response.npz")
        p = np.load(old / "basis.npz")["q"]
        q = np.load(archive / "refit.npz")["cq"].ravel()
        v = np.load(archive / "reverse.npz")
        self.assertEqual(str(a["positions"]), str(v["positions"]))
        y, z = v["rows"]
        np.testing.assert_allclose(
            1 + a["O"] @ (q - p),
            y[:, :, 2] * z[:, :, 2] * np.exp(y[:, :, 1] - z[:, :, 1]),
            rtol=0,
            atol=1e-7,
        )

    def test_folds(self):
        with contextlib.chdir(root / "fcc"):
            got = fit_data()
        data = read("fcc/models.json")
        p = np.load(old / "basis.npz")["q"]
        for k, u in got["arms"].items():
            np.testing.assert_allclose(
                u["cv"], data["arms"][k]["cv"], rtol=1e-7, atol=1e-8
            )
            q = np.load(root / "fcc" / (k + ".npz"))["cq"].ravel()
            np.testing.assert_allclose(q - p, u["delta"], atol=1e-9, rtol=1e-8)
            self.assertTrue(u["safe"])
            self.assertEqual(u["gate"], data["arms"][k]["gate"])
        self.assertGreater(min(got["arms"]["robust"]["loo_cos"]), 0.99)
        self.assertLess(min(got["arms"]["ordinary"]["loo_cos"]), 0.0)

    def test_order_projection(self):
        x = saved("direct")
        q, l = x[2:4]
        d = structure(q, l)
        self.assertAlmostEqual(d["slope"], structure(q, l + q)["slope"])
        before = np.var(l.mean(1))
        after = np.var((l - q * d["slope"]).mean(1))
        self.assertAlmostEqual(d["fraction_log_between_removed"], 1 - after / before)

    def test_bcc_weights(self):
        with contextlib.chdir(root / "bcc"):
            v, s, q, l, rev = current()
        self.assertTrue(rev)
        self.assertEqual(q.shape, (24, 1024))
        self.assertEqual(v.shape, (2, 256, 24, 4))
        self.assertTrue((abs(s) == 1).all())
        a = read("bcc/pilot-order.json")["paired"]["all"]["gain"]
        np.testing.assert_allclose(
            independent(v[0], v[1]), [-a["raw"], a["se"]], atol=1e-9, rtol=0
        )

    def test_fcc_weights(self):
        x = np.load(root / "fcc/fresh.npz")
        data = read("fcc/results.json")
        self.assertEqual(len(x["rows"][0]), 96 if data["large_bank"] else 32)
        for name, v in zip(x["names"][1:], x["rows"][1:], strict=True):
            a = data["all"][name]
            np.testing.assert_allclose(
                independent(x["rows"][0], v), [a["raw"], a["se"]], atol=1e-9, rtol=0
            )

    def test_paired_change(self):
        from order import temporal_contrast

        rng = np.random.default_rng(10)
        v = np.zeros((2, 16, 24, 4))
        v[1, :, :, 0] = rng.normal(size=24)
        v[1, -4:, :, 0] += np.arange(24)
        mu, err = temporal_contrast(v, True, 4)
        self.assertAlmostEqual(mu, 11.5)
        self.assertAlmostEqual(err, np.arange(24).std(ddof=1) / np.sqrt(24))

    def test_weight_influence(self):
        from report136 import sensitivity

        p, v, _ = np.load(root / "fcc/fresh.npz")["rows"]
        d = sensitivity(p, v)
        i = d["chain"]
        self.assertAlmostEqual(d["local_mean"] + d["weight_term"], independent(p, v)[0])
        self.assertAlmostEqual(
            d["drop_chain"][i], independent(np.delete(p, i, 1), np.delete(v, i, 1))[0]
        )
        self.assertGreater(d["weight_contribution"], independent(p, v)[0])
        self.assertLess(d["drop_chain"][i], 0)

    def test_stress_replay(self):
        for k, names in [
            ("bcc", {"joint", "parent"}),
            ("fcc", {"robust", "ordinary", "parent"}),
        ]:
            path = root / k
            x = np.load(path / "extreme.npz")["x"]
            t = read(k + "/stress.json")
            self.assertEqual(
                t["positions_sha256"], hashlib.sha256(x.tobytes()).hexdigest()
            )
            self.assertEqual(set(t["errors"]), names)
            for err in t["errors"].values():
                self.assertEqual(np.shape(err), (len(x), 6))
                self.assertTrue((np.abs(err) < limits).all())


if __name__ == "__main__":
    unittest.main()
