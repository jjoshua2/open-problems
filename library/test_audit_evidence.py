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

    def test_pair_advisory_requires_matching_pr_cell_and_success(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "data").mkdir()
            rows = root / "data/entries.csv"
            header = "pr,team,instance_id,checks\n"
            rows.write_text(header + "583,jjoshua2,Gas/A,own sampling\n")
            folder = root / "audit/runs/583-example"
            folder.mkdir(parents=True)
            summary, plan = folder / "summary.json", folder / "plan.json"
            summary.write_text('{"passed": true}')
            for instance in ("Gas/B", "Gas/A"):
                plan.write_text(json.dumps({"instance_id": instance}))
                self.assertEqual(len(list(audit.unlinked_pairs(root))), int(instance == "Gas/A"))
            summary.write_text('{"passed": false}')
            self.assertFalse(list(audit.unlinked_pairs(root)))
            summary.write_text('{"passed": true}')
            for line in ["583,jjoshua2,Gas/A,accelerated", "584,jjoshua2,Gas/A,own sampling"]:
                rows.write_text(header + line + "\n")
                self.assertFalse(list(audit.unlinked_pairs(root)))

    def test_match_needs_both_numbers(self):
        r = dict(energy=-.024425487665025593, sigma=2.931811677405487e-7)
        self.assertTrue(audit.match("-.02442549", "2.9e-7", r))
        self.assertFalse(audit.match("-.02442549", "2.1e-7", r))
        self.assertFalse(audit.match("-.02442550", "2.9e-7", r))
        self.assertFalse(audit.match("-.02442549", "", r))

    def test_copied_numbers_on_another_pr(self):
        r = audit.archived(audit.ROOT / "data/Q-04-113p20")
        row = dict(pr="537", instance_id=r["instance"], energy=str(r["energy"]),
                   sigma=str(r["sigma"]), full_energy="", full_sigma="")
        def matches(**changes):
            return audit.matching_cards(dict(row, **changes), [r], "full_energy", "full_sigma")
        self.assertEqual(matches(), [r])
        self.assertFalse(matches(instance_id="another cell"))
        self.assertFalse(matches(full_sigma=row["sigma"]))
        self.assertFalse(matches(full_energy=row["energy"], full_sigma="0.0001"))

    def test_resubmission_pins_and_pair_selection(self):
        from unittest import mock
        self.assertEqual(recheck.resubmissions(), {"535": "151", "537": "114", "538": "141"})
        with mock.patch.object(recheck, "inputs", return_value=[]) as inputs:
            self.assertEqual(recheck.main(["537", "--prepare"]), 0)
            self.assertEqual(inputs.call_args.args[0], recheck.checkpoint(114, q04=True))
            self.assertEqual(inputs.call_args.args[1].parent.name, "114")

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
