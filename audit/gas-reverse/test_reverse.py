"""Check signs, normalization, address mapping and compatibility with the earlier bank."""

import json
import unittest
from pathlib import Path

import numpy as np
from analyze_reverse import contrast
from energy_tails import point, run
from read_energy import CONFIRM, REVERSE, event, layout, liquid


class Reverse(unittest.TestCase):
    def test_addresses(self):
        stride, order = layout(REVERSE)
        self.assertEqual(stride, 4)
        for i, h in enumerate(order):
            for t in (0, 31, 32, 511):
                z = event(REVERSE, (t, i))
                self.assertEqual(z["key"], f"{1363091 + h // 8}-{128 * (t // 32):04d}")
                self.assertEqual(z["local"], 4 * (t % 32) + 3)
                self.assertEqual(z["chain"], h % 8)
                self.assertEqual(h % 8 < 4, i < 16)

    def test_direction(self):
        # Use the original bank as a sign test only. Treating its first
        # column as 'trial' must reverse every contrast and its influence.
        rows, _, _, _ = liquid(CONFIRM)
        report, inf, _ = contrast(rows)
        forward, y = point(*rows)
        reverse, _ = point(*rows, orientation=-1)
        self.assertAlmostEqual(forward["gain"], -report["gain"][0])
        self.assertAlmostEqual(reverse["gain"], report["gain"][0])
        self.assertAlmostEqual(reverse["chain"], forward["chain"])
        self.assertGreater(forward["gain"], 0)
        self.assertFalse(reverse["above"])
        np.testing.assert_allclose(inf, -y, rtol=0, atol=1e-9)
        # A multiplicative wavefunction constant must cancel.
        rows[1, :, :, 1] += 14.25
        shifted, _, _ = contrast(rows)
        np.testing.assert_allclose(shifted["gain"], report["gain"], rtol=0, atol=1e-9)

    def test_previous_study(self):
        expected = json.loads(
            (
                Path(__file__).resolve().parents[1] / "gas-energy/fcc/tails.json"
            ).read_text()
        )
        self.assertEqual(
            json.loads(json.dumps(run(), default=lambda x: x.item())), expected
        )


if __name__ == "__main__":
    unittest.main()
