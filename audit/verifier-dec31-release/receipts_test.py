"""Run with python receipts_test.py from this directory. No network or runner required."""
import collections
import copy
import json
import unittest

import read_receipts as reader


class ReceiptTest(unittest.TestCase):
    def setUp(self):
        root = reader.HERE / "mps-229/retry"
        self.group = {name: json.loads((root / (name + ".json")).read_text())
                      for name in ("first", "second", "plan", "entry", "summary")}

    def test_workflow_scope(self):
        self.assertEqual(collections.Counter(r["workflow"] for r in reader.PINS.values()),
                         dict(local=1, control=1, flags=23, mpo=30, gas=14))
        flags = {int(r["pr"]) for r in reader.table("recheck-plan.csv") if r["action"] == "recheck"}
        self.assertEqual(flags, {k for k, r in reader.PINS.items() if r["workflow"] == "flags"})
        self.assertEqual({k for k, r in reader.PINS.items() if r["workflow"] in ("gas", "control")},
                         {int(r["pr"]) for r in reader.table("inventory.csv") if r["official_record"] == "yes"})

    def test_local(self):
        self.assertEqual(reader.validate(229, self.group)[0], "verified")

    def test_outcomes(self):
        self.group.pop("entry")
        self.assertEqual(reader.validate(229, self.group)[0], "partial")
        self.group["summary"] = dict(passed=False, problems=["error"], failed_stage="second")
        self.assertEqual(reader.validate(229, self.group)[0], "failed")
        self.group.pop("first")
        self.assertEqual(reader.validate(229, self.group)[0], "partial")

    def test_corruption(self):
        for key, changes in [
            ("first", dict(qualified=False)), ("second", dict(seed=20270229)),
            ("entry", dict(research={})), ("entry", dict(measurements=[])),
            ("entry", dict(sigma_per_site=-1)), ("entry", dict(energy_per_site=-1000)),
            ("entry", dict(accelerated_pair=True)), ("entry", dict(verified=False)),
            ("summary", dict(energy_per_site=-1)), ("summary", dict(passed="yes")),
            ("summary", dict(unreliable_sigma_seeds=[20280229])),
            ("summary", dict(problems=["error"])), ("summary", dict(mode="accelerated")),
        ]:
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                g = copy.deepcopy(self.group)
                g[key].update(changes)
                reader.validate(229, g)

    def test_provenance(self):
        for field in ("verifier_commit", "verifier_sha256", "checkpoint_sha256", "instance_sha256"):
            with self.subTest(field=field), self.assertRaises(ValueError):
                g = copy.deepcopy(self.group)
                for name in g.keys() - {"summary"}:
                    g[name]["provenance" if name == "plan" else "research"][field] = "0" * 64
                reader.validate(229, g)


class SampledControlTest(unittest.TestCase):
    def test_polarized_control(self):
        root = reader.HERE / "jobs/53058272054/164296701242/16"
        group = {p.stem: json.loads(p.read_text()) for p in root.glob("*.json")}
        self.assertEqual(reader.validate(16, group)[0], "verified")
        for key, changes in [
            ("first", dict(variant="second")), ("second", dict(stop="time_cap")),
            ("plan", dict(seeds=[20290016, 20290016])), ("summary", dict(warnings=[[], []])),
            ("first", dict(parameter_hash="0" * 64)), ("second", dict(n_samples=32768)),
            ("entry", dict(energy_per_site=-1)), ("entry", dict(verified=False)),
        ]:
            bad = copy.deepcopy(group)
            bad[key].update(changes)
            with self.assertRaises(ValueError, msg=(key, changes)):
                reader.validate(16, bad)

    def test_incomplete_mpo_and_recovery_commit_are_distinct(self):
        root = reader.HERE / "jobs/53055132951/164286548746/523"
        group = {p.stem: json.loads(p.read_text()) for p in root.glob("*.json")}
        self.assertEqual(reader.validate(523, group)[0], "failed")
        group["plan"]["provenance"]["verifier_commit"] = reader.RECOVERY_523[0]
        with self.assertRaises(ValueError):
            reader.validate(523, group)


if __name__ == "__main__":
    unittest.main()
