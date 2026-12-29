"""Offline checks for the December 29 evidence review and change detection."""
from collections import Counter
import csv
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import audit_evidence as evidence
import triage as t


class BudgetTriage(unittest.TestCase):
    def test_followup_review_must_extend_snapshot(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = root / "sources.csv"
            manifest.write_text("path,reviewed_blob\na.md,"+"1"*40+"\n")
            updates = root / "reviews.csv"
            fields = "path,previous_blob,revision,reviewed_blob,note\n"
            first = f"a.md,{'1'*40},{'a'*40},{'2'*40},First review\n"
            second = f"a.md,{'2'*40},{'b'*40},{'3'*40},Second review\n"
            updates.write_text(fields+first+second)
            row, = t.reviewed_sources(manifest)
            self.assertEqual(row["reviewed_blob"], "3"*40)
            self.assertEqual(row["review_note"], "Second review")
            for invalid in (second, first+first, first.replace("First review", "")):
                updates.write_text(fields+invalid)
                with self.assertRaises(ValueError):
                    t.reviewed_sources(manifest)

    def test_review_coverage_and_followups(self):
        rows, logs = t.load()
        summary = t.audit(rows, logs)
        reviewed = [r for r in rows.values() if r.get("budget_audit")]
        self.assertEqual(summary["reviewed budget summaries"], len(reviewed))
        with (t.ROOT / "audit/budget/sources.csv").open(newline="") as f:
            files = list(csv.DictReader(f))
        expected = {(key, item["path"], item["source_commit"])
                    for item in files for key in item["ids"].split()}
        actual = {(r["id"], s["path"], s["commit"]) for r in reviewed for s in r["sources"]}
        self.assertEqual(actual, expected)
        self.assertEqual(len({s["path"] for s in files}), len(files))
        self.assertIn("followup", rows["E-398"]["sources"][0])
        self.assertIn("−0.682917", str(t.search(["E-398"], rows, logs)))
        self.assertEqual(rows["E-402"]["evidence"], "first-sampler-twice")
        self.assertEqual(rows["E-209"]["evidence"], "no-usable-measurement")
        self.assertEqual(rows["F-205"]["outcome"], "inconclusive")
        self.assertEqual(rows["F-227"]["review"]["action"], "park")
        self.assertIn("E-400", rows["F-148"]["review"]["related"])

    def test_review_cannot_hide_source_change_or_claim_official_credit(self):
        rows, logs = t.load()
        key = "E-398"
        src = rows[key]["sources"][0]
        logs[src["path"]] += "\nNew information"
        t.annotate_sources(t.ROOT, rows, logs)
        self.assertIn(src["path"], t.audit(rows, logs)["reviewed sources changed since audit"])
        self.assertIn("Changed since audit", str(t.search([key], rows, logs)))
        rows[key]["evidence"] = "official-verifier-fullbudget"
        with self.assertRaisesRegex(ValueError, key):
            t.validate(rows, logs)

    def test_expanded_leads_do_not_promote_or_demote(self):
        for text in ("No energy.", "One seed per cell", "Only the second sampler was run.",
                     "The warm-up fix", "Our own Laplacian"):
            r = dict(evidence="official-verifier-fullbudget", result=text)
            self.assertTrue(t.pair_warning(r))
            self.assertEqual(r["evidence"], "official-verifier-fullbudget")

    def test_rollup_uses_actual_cards_and_excludes_policy(self):
        rows, logs = t.load()
        sources = rows["E-488"]["sources"]
        self.assertEqual(Counter(s["report_kind"] for s in sources),
                         {"policy": 1, "unresolved": 3, "single-full": 1, "reduced": 5,
                          "first-twice": 1, "accelerated-first-twice": 27})
        self.assertEqual(Counter(s["match"] for s in sources if s.get("archive")),
                         {"both-seeds": 22, "printed-combination": 6})
        self.assertEqual(len({s["archive"] for s in sources if s.get("archive")}), 28)
        for s in sources:
            if not s.get("archive"):
                continue
            folder = t.ROOT / "data" / s["archive"]
            card = json.loads((folder / "entry.json").read_text())
            self.assertEqual(card["variants"], ["first", "first"])
            info = evidence.archived(folder)
            if s["report_kind"] == "accelerated-first-twice":
                self.assertTrue(info["cpp_1"] and info["cpp_2"])
            else:
                self.assertIsNone(info)
            if s.get("needs_review"):
                continue  # changed text is flagged separately, not the text that was matched
            body = logs[s["path"]]
            if s["match"] == "both-seeds":
                for item in card["measurements"]:
                    self.assertIn(str(item["seed"]), body)
            else:
                for field in ("energy_per_site", "sigma_per_site"):
                    self.assertIn(f"{1e6 * card[field]:.2f}", body)
        self.assertEqual(Counter(s["report_kind"] for s in rows["E-489"]["sources"]),
                         {"metadata-only": 1, "diagnostics": 1, "reduced": 1, "unresolved": 20})

    def test_quoted_entry_and_later_pair_share_a_seed(self):
        folder = t.ROOT / "data/Q-04-3d14-rs40"
        first, later = [json.loads((folder / name).read_text()) for name in ("entry.json", "entry-second.json")]
        self.assertEqual(first["variants"], ["first", "first"])
        self.assertEqual(later["variants"], ["first", "second"])
        self.assertEqual({m["seed"] for m in first["measurements"]} &
                         {m["seed"] for m in later["measurements"]}, {731374921})

    def test_protocol_guard_matches_exact_estimate_only(self):
        records = evidence.read(t.ROOT / "audit/budget/entries.csv")
        self.assertEqual(len({(r["pr"], r["instance_id"]) for r in records}), 37)
        self.assertEqual(sum(r["checks"] == "upstream pair" for r in records), 7)
        example = next(r for r in records if r["pr"] == "221")
        original = evidence.read
        def run(**new):
            def inputs(path):
                if path == t.ROOT / "data/entries.csv":
                    return [dict(example, checks="upstream pair", team="jjoshua2", full_energy="",
                                 full_sigma="", **new)]
                return original(path)
            with patch.object(evidence, "read", inputs):
                return evidence.scan()[1]
        self.assertTrue(any("#221" in err for err in run()))
        self.assertFalse(run(energy="-0.68"))
        self.assertFalse(run(sigma="0.001"))
        self.assertFalse(run(instance_id="other"))
