"""Exercise both weighting directions, chain errors, conditioning and the fit guard."""

import hashlib
import json
import unittest
from pathlib import Path

import numpy as np
from analysis30 import contrasts, splits
from bounded import condition, digest, limits, metrics, old, trust

root = Path(__file__).resolve().parent


class TestRefit(unittest.TestCase):
    def test_control_orientation(self):
        e = np.ones((4, 6, 8)) * np.array([8.0, 5.0, 7.0, 6.0])[:, None, None]
        v = contrasts(
            e,
            e * 0,
            e * 0,
            np.ones_like(e),
            dict(raw=[1, -1, 0, 0], matched=[0, -1, 1, 0], motion=[0, -1, 0, 1]),
            list("PJCM"),
            False,
        )
        self.assertEqual(
            [v[k]["raw"] for k in ("raw", "matched", "motion")], [3.0, 2.0, 1.0]
        )

    def test_reverse_with_signs(self):
        # Sampling the candidate with probabilities 1/6,1/6,4/6.
        h = np.array([[3.0, 0.5, 1.0], [0.5, 4.0, -0.4], [1.0, -0.4, 5.0]])
        p = np.array([[1.0, 1.0, 2.0], [2.0, 1.0, -1.0]])
        energy = np.diag(p @ h @ p.T) / (p * p).sum(1)
        ix = np.array([0, 1, 2, 2, 2, 2])
        e = (p @ h / p)[:, ix, None]
        l = np.log(abs(p[:, ix, None]))
        sg = np.sign(p[:, ix, None])
        d = contrasts(e, l, e, sg, {"gain": [-1, 1]}, ["trial", "parent"], False)
        self.assertAlmostEqual(d["states"]["parent"]["energy"], energy[1])
        for k in ("raw", "adjusted"):
            self.assertAlmostEqual(d["gain"][k], energy[1] - energy[0])

    def test_whole_chain(self):
        rng = np.random.default_rng(12)
        a = rng.normal(size=(2, 16, 10, 4))
        s = np.ones((2, 16, 10))

        def run(k):
            return splits(
                a.repeat(k, axis=1),
                s.repeat(k, axis=1),
                ["a", "b"],
                dict(gain=[-1, 1]),
                False,
            )

        v, u = run(1), run(3)
        for key in ["raw", "se", "adjusted_se", "max_chain_shift"]:
            self.assertAlmostEqual(v["all"]["gain"][key], u["all"]["gain"][key])

    def test_signed_support(self):
        self.assertTrue(metrics(np.ones(160))["passes"])
        self.assertFalse(metrics(-np.ones(160))["passes"])
        self.assertFalse(metrics(np.r_[1.25, np.ones(159)])["passes"])

    def test_cancellation(self):
        # The three signed contributions are 1, 1000, -1000.
        np.testing.assert_array_equal(
            condition(np.array([2.0, 1.0]), np.array([[500.0, -1000.0], [0.25, 0.25]])),
            [2001.0, 1.0],
        )

    def test_fixed_training_pencil(self):
        b = dict(np.load(old / "basis.npz"))
        self.assertFalse(metrics(b["P"] @ b["v"])["passes"])
        v, c = trust(b["P"], b["H"], b["q"])
        self.assertTrue(c["passes"])
        self.assertTrue(np.isfinite(v).all())
        self.assertGreater(c["training_gain"], 0)
        self.assertGreater(c["weight_count"], 156.8)
        self.assertLess(c["max_share"], 0.01)
        # Adding a constant to H must not change the bounded direction.
        w, _ = trust(b["P"], b["H"] + 0.01 * b["P"], b["q"])
        np.testing.assert_allclose(b["P"] @ v, b["P"] @ w, rtol=0, atol=1e-6)

    def test_old_numerical_failure(self):
        t = json.loads((old / "check-refit.json").read_text())
        x = np.abs(t["errors"]["refit"])
        self.assertTrue((x[:2] < limits).all())
        self.assertFalse((x[2] < limits).all())

    def test_bounded_fixture(self):
        # Lock the successful check to the exact compressed-pair fixture that failed.
        fixed = root / "fcc"
        before = json.loads((old / "check-refit.json").read_text())
        after = json.loads((fixed / "check-refit.json").read_text())
        meta = json.loads((fixed / "bounded.json").read_text())
        self.assertEqual(meta["source"], digest(old / "basis.npz"))
        self.assertEqual(meta["sha256"], digest(fixed / "refit.npz"))
        self.assertEqual(before["positions_sha256"], after["positions_sha256"])
        self.assertEqual(before["columns"], after["columns"])
        self.assertGreater(meta["rejected"]["condition"][2], 1000)
        self.assertLess(max(meta["bounded"]["condition"]), 1000)
        self.assertTrue((np.abs(after["errors"]["refit"]) < limits).all())
        with np.load(old / "basis.npz") as b, np.load(fixed / "refit.npz") as w:
            self.assertTrue(metrics(b["P"] @ np.r_[1, w["cq"].ravel()])["passes"])

    def test_saved_paired_results(self):
        # Independent check using only three totals per chain. No calls to splits,
        # estimate or the normalizer in the main reporting path.
        def compare(path, key, sampled, other, direction):
            ref = json.loads(path.read_text())["all"][key]
            w = np.exp(2 * (other[:, :, 1] - sampled[:, :, 1]))
            count, chains = w.shape
            sums = np.stack(
                [sampled[:, :, 0].sum(0), (w * other[:, :, 0]).sum(0), w.sum(0)]
            )

            def gain(totals, n):
                return direction * (totals[0] / n - totals[1] / totals[2])

            total = sums.sum(1)
            v = gain(total, chains * count)
            j = gain(total[:, None] - sums, (chains - 1) * count)
            err = np.sqrt((chains - 1) / chains * np.sum((j - j.mean()) ** 2))
            np.testing.assert_allclose(
                [v, err], [ref["raw"], ref["se"]], rtol=0, atol=1e-9
            )

        bcc = root / "bcc"
        one = [dict(np.load(p)) for p in sorted(bcc.glob("joint-*.npz"))]
        two = [dict(np.load(p)) for p in sorted(bcc.glob("back-*.npz"))]
        self.assertEqual((len(one), len(two)), (8, 5))
        for i, key in enumerate(["joint", "matched", "motion"]):
            compare(
                bcc / "bcc.json",
                key,
                np.concatenate([a["base"] for a in one]),
                np.concatenate([a["rows"][i] for a in one]),
                1,
            )
        compare(
            bcc / "direct.json",
            "gain",
            np.concatenate([a["trial"] for a in two]),
            np.concatenate([a["rows"] for a in two]),
            -1,
        )
        with np.load(root / "fcc" / "reverse.npz") as a:
            compare(root / "fcc" / "fcc.json", "gain", *a["rows"], -1)

    def test_stress_positions(self):
        for family, suffix, trial in [
            ("fcc", "", "refit"),
            ("bcc", "", "joint"),
            ("bcc", "-direct", "joint"),
        ]:
            with self.subTest(family=family, suffix=suffix):
                d = root / family
                check = json.loads((d / f"stress{suffix}.json").read_text())
                with np.load(d / f"extreme{suffix}.npz") as a:
                    positions = a["x"]
                fingerprint = hashlib.sha256(positions.tobytes()).hexdigest()
                self.assertEqual(check["positions_sha256"], fingerprint)
                self.assertEqual(set(check["errors"]), {trial, "parent"})
                self.assertTrue(1 <= len(positions) <= 2)
                for rows in check["errors"].values():
                    self.assertEqual(np.shape(rows), (len(positions), len(limits)))
                    self.assertTrue((np.abs(rows) < limits).all())


if __name__ == "__main__":
    unittest.main()
