"""Run from the evidence directory. No sampler or fitter needed."""

import json
import unittest
from pathlib import Path
import numpy as np

from energy_report import difference, pair, validate_pair
from read_energy import BCC, SCREEN, CONFIRM, event, layout
from analysis30 import splits


class Energy(unittest.TestCase):
    def test_constant_shift(self):
        p = np.random.default_rng(41).normal(size=(80, 16, 4))
        q = p.copy()
        q[:, :, 1] += 1123
        q[:, :, 0] -= 0.125
        gain, deletions = pair(p, q)
        np.testing.assert_allclose(np.r_[gain, deletions], 0.125, rtol=0, atol=1e-14)

    def test_direction_and_deletion(self):
        rng = np.random.default_rng(62)
        p = rng.normal(size=(80, 16, 4))
        q = p + rng.normal(size=p.shape) * 0.15
        q[:, :, 0] -= 0.23
        signs = np.ones((2, 80, 16))
        signs[1, 6, 3] = -1
        for a, b, sign in [(p, q, 1), (q, p, -1)]:
            c = splits(
                np.stack([a, b]), signs, ["a", "b"], dict(gain=[sign, -sign]), True
            )["all"]
            lo, hi = validate_pair(c["gain"], a, b, sign)
            self.assertLess(lo, hi)
            self.assertGreater(lo, 0)
            self.assertEqual(c["states"]["b"]["flips"], 1)

    def test_addresses(self):
        self.assertEqual(
            event(BCC, (2047, 63), BCC[0]),
            dict(key="1006441-3840", local=127, chain=63),
        )
        for seeds in [SCREEN, CONFIRM]:
            stride, order = layout(seeds)
            for c, idx in enumerate(order):
                self.assertEqual(
                    event(seeds, (2048 // stride - 1, c)),
                    dict(key=f"{seeds[idx // 8]}-1920", local=127, chain=idx % 8),
                )
                self.assertEqual(c < len(order) // 2, idx % 8 < 4)
        self.assertEqual(
            event(SCREEN, (16, 9)), dict(key="1363071-0128", local=7, chain=5)
        )
        self.assertEqual(
            event(CONFIRM, (0, 8)), dict(key="1363083-0000", local=3, chain=0)
        )

    def test_independent(self):
        z = difference([-2, 0.03], [-2.2, 0.04])
        self.assertAlmostEqual(z["se"], 0.05)
        self.assertAlmostEqual(z["z"], 4.0)

    def test_screen(self):
        d = json.loads(
            (Path(__file__).resolve().parent / "screen/report.json").read_text()
        )
        self.assertEqual(d["summary"]["diagnostics"]["n_samples"], 4096)
        for k, l in [("high", "low"), ("seed1", "seed2")]:
            a, b = d["parts"][k], d["parts"][l]
            self.assertEqual(sorted(a["indices"] + b["indices"]), list(range(16)))
            self.assertAlmostEqual(
                (a["parent"][0] + b["parent"][0]) / 2, d["parent_estimate"][0]
            )
        g = d["summary"]["contrasts"]["all"]["gain"]
        self.assertAlmostEqual(
            g["raw"], d["parent_estimate"][0] - d["trial_estimate"][0]
        )
        self.assertAlmostEqual(
            d["threshold"],
            max(0.03, 3 * max(g["se"], g["influence"]["sigma_blocking"])),
        )
        self.assertFalse(d["passed"])


if __name__ == "__main__":
    unittest.main()
