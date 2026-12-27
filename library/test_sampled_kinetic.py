"""Offline consistency and negative checks for the retained HEG kinetic fixtures."""
import csv
import importlib.util
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recheck


@unittest.skipUnless(importlib.util.find_spec("numpy"), "requires numpy")
class SampledKinetic(unittest.TestCase):
    def test_no_duplicate_positions_and_stable_ties(self):
        import audit_sampled_kinetic as audit
        import numpy as np
        self.assertEqual(list(audit.select([1]*4, [1]*4, [1]*4).values()), [0, 1, 2, 3])
        self.assertEqual(list(audit.select([0, 5, 4, 2, 1], [0, -2, 1, 3, 5],
                                          [0, 0, 2, -4, -7]).values()), [0, 4, 1, 3])
        with self.assertRaises(ValueError):
            audit.select([1]*4, [1]*4, [0, 1, np.inf, 2])

    def test_rejects_damaged_fixture(self):
        import audit_sampled_kinetic as audit
        _, digest = audit.archive(98)
        path = audit.FIXTURES / "98.json"
        for key in ("positions", "duplicate", "nonfinite", "source"):
            data = json.loads(path.read_text())
            if key == "positions":
                data["x"][1][0] += 1.
            elif key == "duplicate":
                data["indices"]["closest_pair"] = 0
            elif key == "nonfinite":
                data["kinetic"][3] = float("nan")
            else:
                data["archive_sha256"] = "0"*64
            with self.assertRaises(ValueError):
                audit.fixture_arrays(data, 98, digest, 74)

    def test_all_retained_kinetic_comparisons(self):
        import audit_sampled_kinetic as audit
        import numpy as np
        samples = json.loads((audit.HERE / "sampled_heg.json").read_text())
        records = json.loads((audit.HERE / "sampled_kinetic.json").read_text())
        with (audit.HERE / "sampled_kinetic.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(set(samples), set(records))
        self.assertEqual({row["pr"] for row in rows}, set(records))
        self.assertEqual(len(rows), 26)
        for row in rows:
            n = int(row["pr"])
            result = records[str(n)]
            pin, digest = audit.archive(n)
            sites = int(pin["instance"].split("_")[1])
            self.assertTrue(result["diagnostic_only"] and not result["claim_ready"])
            self.assertEqual(result["pr"], n)
            self.assertEqual(result["checkpoint"], pin["weights_sha256"])
            self.assertEqual(result["verifier"], "72f650077b96f8098e1c9b7b81d57251ea45caa5")
            self.assertEqual(result["instance"], pin["instance"])
            self.assertEqual(row["instance"], pin["instance"])
            self.assertEqual(row["method"], result["method"])
            path = audit.FIXTURES / f"{n}.json"
            self.assertEqual(audit.HERE / row["fixture"], path)
            self.assertEqual(result["fixture_sha256"], recheck.digest(path))
            _, saved = audit.fixture_arrays(json.loads(path.read_text()), n, digest, sites)
            ref = np.asarray(result["reference_ha"])
            self.assertEqual(ref.shape, (4,))
            self.assertTrue(np.isfinite(ref).all())
            self.assertEqual(result["alerts"], [])
            self.assertEqual(row["fixed_alerts"], "")
            for name in ("saved", "fixed", "old"):
                values = saved if name == "saved" else np.asarray(result[name]["kinetic"])
                self.assertEqual(values.shape, ref.shape)
                self.assertTrue(np.isfinite(values).all())
                delta = np.abs(values - ref)
                matches = int(np.sum(delta <= 1e-7 + 1e-7 * np.abs(ref)))
                self.assertEqual(matches, int(row[name+"_match"]))
                self.assertEqual(matches, result["errors"][name]["within_tolerance"])
                self.assertEqual(float(delta.max()), float(row[name+"_worst_ha"]))
                self.assertEqual(float(delta.max()), result["errors"][name]["max_abs_ha"])
                self.assertAlmostEqual(delta.max()*1e6/sites, float(row[name+"_worst_uha_e"]), places=10)
                if name in ("saved", "fixed"):
                    self.assertEqual(matches, 4)
                else:
                    self.assertLess(matches, 4)
            fixed = np.asarray(result["fixed"]["kinetic"])
            for key, diff in (("recorded_vs_fresh", saved-fixed), ("fresh_vs_independent", fixed-ref),
                              ("recorded_vs_independent", saved-ref)):
                check = result["diagnostics"][key]
                self.assertEqual(check["n"], 4)
                self.assertAlmostEqual(check["max_abs"], np.abs(diff).max()*1e6/sites, places=10)
                self.assertAlmostEqual(check["rms"], np.sqrt(np.mean(diff**2))*1e6/sites, places=10)


if __name__ == "__main__":
    unittest.main()
