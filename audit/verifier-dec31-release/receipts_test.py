"""Run with python receipts_test.py from this directory. No network or runner required."""
import collections
import copy
import json
import unittest
from unittest.mock import patch

import summarize as ledger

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


class LedgerTest(unittest.TestCase):
    def test_17_distinct_handoff(self):
        root = reader.HERE / "jobs/53057245032/164293382636/17"
        group = {p.stem: json.loads(p.read_text()) for p in root.glob("*.json")}
        self.assertEqual(reader.validate(17, group)[0], "failed")
        plan = group["plan"]
        plan["provenance"]["verifier_commit"] = reader.RECOVERY_17
        with self.assertRaisesRegex(ValueError, "recovery plan"):
            reader.validate(17, group)
        plan["max_hours"] = 5.25
        plan["inputs"].extend(["--chunk-size", "8"])
        with self.assertRaisesRegex(ValueError, "wrong first measurement"):
            reader.validate(17, group)
        self.assertEqual(reader.validate(17, {"plan": plan})[0], "partial")
        plan["seeds"][1] += 1
        with self.assertRaisesRegex(ValueError, "seeds"):
            reader.validate(17, {"plan": plan})

    def test_timeout_is_an_evidence_gap(self):
        for row in reader.table("timeouts.csv"):
            pr = int(row["pr"])
            path = reader.HERE / "jobs" / row["run"] / row["job"] / row["pr"]
            group = {"plan": json.loads((path / "plan.json").read_text())}
            self.assertEqual(reader.validate(pr, group), ("partial", "missing summary"))
            record = ledger.details(pr, path)
            self.assertEqual((record["status"], record["stop"]), ("interrupted", "workflow_timeout"))
            self.assertFalse(any(record[k] for k in ("samples", "energy", "delta_per_site", "sigma")))
            sampler, = ledger.sampled_cards([record])
            self.assertEqual(sampler["spin_report"], "missing")
            self.assertNotIn("card", sampler)
            with self.assertRaises(ValueError):
                reader.timeout_receipt(pr, path, {**group, "first": {}})
            with patch.object(reader, "table", return_value=[dict(row, plan_sha256="0"*64)]):
                with self.assertRaisesRegex(ValueError, "file changed"):
                    reader.timeout_receipt(pr, path, group)

    def test_495_fallback_is_not_a_recovery(self):
        root = reader.HERE / "jobs/53056540980/164291090836/495"
        group = {p.stem: json.loads(p.read_text()) for p in root.glob("*.json")}
        self.assertEqual(reader.validate(495, group)[0], "failed")
        plan = group["plan"]
        plan["provenance"]["verifier_commit"] = reader.RECOVERY_495
        with self.assertRaisesRegex(ValueError, "recovery plan"):
            reader.validate(495, group)
        plan["inputs"].extend(["--chunk-size", "4"])
        plan["runtime"]["env"]["OMP_NUM_THREADS"] = "4"
        with self.assertRaisesRegex(ValueError, "wrong first measurement"):
            reader.validate(495, group)
        self.assertEqual(reader.validate(495, {"plan": plan})[0], "partial")

    def test_split_host_selection(self):
        row = dict(attempt="recovery-second", pr="17", run=ledger.SPLIT_RUN, batch="", job="12345")
        self.assertIsNone(ledger.second_job([]))
        self.assertEqual(ledger.second_job([row]), "12345")
        for rows in ([row, row], [dict(row, job=ledger.FIRST_17)], [dict(row, pr="16")]):
            with self.assertRaises(ValueError):
                ledger.second_job(rows)

    def test_actual_jobs_including_recovery(self):
        self.assertEqual(len(ledger.JOBS), 70 + int((ledger.FAST_RUN, 495) in ledger.JOBS))
        self.assertEqual(len(set(ledger.JOBS.values())), 48 + int((ledger.FAST_RUN, 495) in ledger.JOBS))
        self.assertEqual(ledger.JOBS[ledger.SPLIT_RUN, 17], "164385700315")
        self.assertEqual(ledger.JOBS["53057245032", 17], "164293382636")
        self.assertEqual(ledger.JOBS["53055132951", 523], "164286548746")
        self.assertEqual(ledger.JOBS[ledger.RECOVERY_RUN, 523], "164307875252")
        path = reader.HERE / "jobs/53055132951/164286548746/523"
        self.assertEqual(ledger.details(523, path)["energy"], "")
        with patch.dict(ledger.JOBS, {("53055132951", 523): "164307875252"}):
            with self.assertRaisesRegex(ValueError, "wrong job"):
                ledger.details(523, path)

    def test_no_pair_or_inferred_time_from_killed_attempt(self):
        r = ledger.details(229, reader.HERE / "mps-229/interrupted")
        self.assertEqual((r["status"], r["failed_stage"]), ("failed", "first"))
        for k in ("energy", "sigma", "delta_per_site", "delta_z_independent", "scoring_seconds"):
            self.assertEqual(r[k], "", k)

    def test_plain_kinetic_comparisons(self):
        control = ledger.details(16, reader.HERE / "jobs/53058272054/164296701242/16")
        first, second = ledger.sampled_cards([control])
        self.assertIn("revrev", first["local_energy"])
        self.assertIn("fdpsi", second["local_energy"])
        for c in (first, second):
            self.assertEqual(c["kinetic_checks"], 256)
            self.assertGreater(c["logabs_rhat"], 1.01)
            self.assertLess(c["e_rhat"], 1.01)
            self.assertIsNone(c["kernel"])

    def test_recovery_has_two_full_checks(self):
        root = reader.HERE / "jobs/53061658974/164307875252/523"
        r = ledger.details(523, root)
        self.assertEqual((r["status"], r["samples"]), ("verified", "512 / 512"))
        self.assertLess(r["max_abs_qr_difference"], 1e-8)
        group = {p.stem: json.loads(p.read_text()) for p in root.glob("*.json")}
        group["second"]["cost"]["spin_sampling"]["limit_gb"] = 9.
        with self.assertRaisesRegex(ValueError, "memory"):
            reader.validate(523, group)

    def test_retain_unreliable_sigma(self):
        r = ledger.details(328, reader.HERE / "jobs/53056540980/164291091117/328")
        self.assertEqual(r["status"], "verified")
        self.assertEqual(r["unreliable_seeds"], "20290328")
        self.assertEqual((r["delta_z_independent"], r["delta_se_independent"]), ("", ""))
        self.assertIn("kinetic_estimators", r["warnings"])

    def test_kinetic_advisory_cannot_disappear(self):
        root = reader.HERE / "jobs/53056540980/164291091070/329"
        group = {p.stem: json.loads(p.read_text()) for p in root.glob("*.json")}
        pair = [group["first"], group["second"]]
        summary = group["summary"]
        ledger.check_diagnostics(pair, summary)
        summary["heg_advisories"][0] = []
        with self.assertRaisesRegex(ValueError, "advisory"):
            ledger.check_diagnostics(pair, summary)
        pair[0]["heg_diagnostics"]["kinetic"]["alerts"] = []
        with self.assertRaisesRegex(ValueError, "advisory"):
            ledger.check_diagnostics(pair, summary)

    def test_comparison_only_with_suitable_errors(self):
        row = ledger.ROWS[16]
        self.assertEqual(ledger.delta_errors(dict(row, sigma="3"), -10., 4., []), (5., -2.))
        for args in ((row, "", "", []), (row, 1., 1., [20290016]), (row, 1., 0., []),
                     (ledger.ROWS[344], 1., 1., []), (ledger.ROWS[229], 1., 1., [])):
            self.assertEqual(ledger.delta_errors(*args), ("", ""))


if __name__ == "__main__":
    unittest.main()
