"""Offline checks for historical evidence classification and replay metadata."""
from pathlib import Path
import csv
import json
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_evidence as audit
import recheck


class Evidence(unittest.TestCase):
    def test_index_and_accelerated_inventory(self):
        rows, errors = audit.scan()
        self.assertEqual(errors, [])
        self.assertGreaterEqual(len(rows), 55)
        r = next(r for r in rows if r["pr"] == "115")
        self.assertEqual((r["seed_1"], r["seed_2"]), (2348977193, 3798032450))
        self.assertTrue(r["cpp_1"] and r["cpp_2"])
        self.assertEqual((r["variant_1"], r["variant_2"]), ("first", "first"))
        self.assertFalse(r["claim_ready"])
        self.assertFalse(next(r for r in rows if r["pr"] == "98")["verified"])

    def test_match_needs_both_numbers(self):
        r = dict(energy=-.024425487665025593, sigma=2.931811677405487e-7)
        self.assertTrue(audit.match("-.02442549", "2.9e-7", r))
        self.assertFalse(audit.match("-.02442549", "2.1e-7", r))
        self.assertFalse(audit.match("-.02442550", "2.9e-7", r))
        self.assertFalse(audit.match("-.02442549", "", r))

    def test_only_named_cards_and_consistent_seeds(self):
        folder = audit.ROOT / "data/Q-04-74p20"
        result = audit.archived(folder)
        self.assertEqual((result["seed_1"], result["seed_2"]), (2751636892, 3947109841))
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            for name in ("entry.json", "score_2751636892.json", "score_3947109841.json"):
                (d/name).write_bytes((folder/name).read_bytes())
            self.assertFalse(audit.archived(d)["verified"])
            c = d / "score_2751636892.json"
            c.write_text(json.dumps(dict(json.loads(c.read_text()), seed=43)))
            with self.assertRaises(ValueError):
                audit.archived(d)

    def test_closed_inputs(self):
        with (recheck.TABLE.parent / "scope.csv").open(newline="") as f:
            original = {r["pr"]: r for r in csv.DictReader(f)}
        for n in (64, 85):
            row = recheck.checkpoint(n)
            self.assertEqual(row["pr_status"], "closed")
            self.assertEqual(row["weights_sha256"], original[str(n)]["weights_sha256"])
            self.assertIn(row["code_commit"], row["code_url"])
        with self.assertRaises(ValueError):
            recheck.checkpoint(88)

    def test_unrelated_artifact_source_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError):
                recheck.materialize(Path(tmp), "state.py",
                                    "https://raw.githubusercontent.com/jjoshua2/qmbl-artifacts/main/state.py",
                                    "0"*64)


if __name__ == "__main__":
    unittest.main()
