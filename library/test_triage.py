"""Offline regression tests. No model imports or external services."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import triage as t
import triage_report


def row(key, paths, outcome="failed"):
    return dict(id=key, outcome=outcome, area="Hubbard", system="6×32",
                idea="Shift stripes", result="Example", evidence="direct-sampling",
                sources=[dict(path=p, commit="a" * 40) for p in paths])


def log(outcome):
    return (f"---\nitem: X-a\nagent: A\nmodel: unknown\nsystem: Hubbard 6x32\n"
            f"outcome: {outcome}\nevidence: own sampling\n---\n")


class TestTriage(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = root = Path(temp.name)
        for sub in ("data", "log", "claims", "library/code", "audit/followup"):
            (root / sub).mkdir(parents=True)
        (root / "data/backlog.jsonl").write_text("")
        (root / "data/entries.csv").write_text(
            "instance_id,pr,team,checks,note,log\n"
            "Hubbard/6x32,51,jjoshua2,screen,warning,a.md\n"
            "Hubbard/16x32,510,jjoshua2,screen,wrong cell,b.md\n")
        (root / "audit/followup/queue.csv").write_text(
            "instance,pr,also_reported_by,group,superseded,checkpoint_sha256\n"
            "Hubbard/6x32,11,51,accelerated,True,abc123\n"
            "Hubbard/16x32,51,,other,True,def456\n")
        self.rows = {"F-100": row("F-100", ["log/a.md", "log/b.md"]),
                     "E-100": row("E-100", ["log/b.md"], "helped")}
        self.logs = {"log/a.md": log("unresolved"), "log/b.md": log("inconclusive"),
                     "log/X-undated.md": "Hubbard 6x32. No header."}
        self.rows["F-100"].update(retry="Better mixing",
                                  review=dict(date="2026-12-29", basis="No contrast", action="repair",
                                              related=["E-100"], instances=["Hubbard/6x32"]))

    def search(self, query, **kwargs):
        return t.search(query.split(), self.rows, self.logs, self.root, **kwargs)

    def test_no_majority_vote_or_implicit_relabeling(self):
        before = json.dumps(self.rows)
        result = t.audit(self.rows, self.logs)
        self.assertEqual(result["F rows with only inconclusive or unresolved headers"], ["F-100"])
        self.assertEqual(result["of those without a review"], [])
        self.assertEqual(result["logs outside summaries"], ["log/X-undated.md"])
        self.assertEqual(json.dumps(self.rows), before)
        self.logs["log/b.md"] = log("mixed")
        self.assertFalse(t.audit(self.rows, self.logs)["F rows with only inconclusive or unresolved headers"])

    def test_missing_or_external_sources_are_unknown(self):
        for path in ("log/missing.md", "other/README.md"):
            self.rows["F-100"] = row("F-100", [path, "log/a.md"])
            result = t.audit(self.rows, self.logs)
            self.assertEqual(result["F rows with only local log sources"], 0)
            self.assertEqual(bool(result["missing log sources"]), path.startswith("log/"))

    def test_pair_warnings(self):
        self.rows["E-100"].update(evidence="official-verifier-fullbudget",
                                  caveats="One full run. The second sampler was not run.")
        self.logs["log/b.md"] = log("unresolved")
        result = t.audit(self.rows, self.logs)
        self.assertEqual(result["verifier labels with only unresolved headers"], ["E-100"])
        self.assertEqual(result["full-budget caveats to check before counting pairs"], ["E-100"])

    def test_negative_needs_control_and_comparison(self):
        self.assertFalse(t.check_log(log("unresolved")))
        self.assertTrue(t.check_log(log("failed")))
        h = "baseline: #51 commit abc123\ncontrol: passed parent replay within 1e-9\n"
        h += "comparison: 0.004 above at 7 SE, threshold 3\nretry: change parent\n"
        text = log("failed").replace("item:", h + "item:")
        self.assertFalse(t.check_log(text))
        self.assertEqual(t.header(text)["baseline"], "#51 commit abc123")
        self.assertTrue(t.check_log(text.replace("passed", "skipped")))
        self.assertTrue(t.check_log(text.replace("comparison:", "# comparison:")))
        self.assertTrue(t.check_log("outcome: helped\n" + text))

    def test_claim_priority_and_separate_sections(self):
        for status in ("done", "released", "paused", "active", "claimed", "open"):
            (self.root / f"claims/{status}.md").write_text(f"---\nstatus: {status}\n---\nHubbard 6×32")
        result = self.search("Hubbard 6x32", limit=1)
        self.assertEqual(result["Check claims"]["total"], 4)
        self.assertEqual(result["Logs outside summaries"]["total"], 1)
        self.assertEqual(result["Failure archive"]["total"], 1)
        self.assertEqual(result["Experiments"]["total"], 1)
        self.assertNotIn("16x32", str(result))
        self.assertNotIn("def456", str(result))
        self.assertIn("abc123", str(result))

    def test_exact_id_and_reverse_link(self):
        result = self.search("f-100")
        self.assertEqual(result["Linked experiments"]["matches"][0]["id"], "E-100")
        self.assertIn("Better mixing", str(result))
        self.assertIn("abc123", str(result))
        self.assertIn("F-100", str(self.search("E-100")["Linked experiments"]))
        self.rows["F-100"]["review"]["related"] = []
        self.assertNotIn("Linked experiments", self.search("F-100"))

    def test_aliases_and_numeric_boundaries(self):
        self.logs["log/new.md"] = "J1-J2 6 × 32 r_s = 40"
        self.assertIn("log/new.md", str(self.search("J1J2 6x32 rs40")))
        self.assertNotIn("log/new.md", str(self.search("J1J2 rs4")))
        self.assertNotIn("#510", str(self.search("#51")))

    def test_review_integrity_and_duplicate_ids(self):
        t.validate(self.rows, self.logs)
        self.rows["F-100"]["review"]["related"] = ["E-999"]
        with self.assertRaisesRegex(ValueError, "E-999"):
            t.validate(self.rows, self.logs)
        (self.root / "data/experiments.jsonl").write_text((json.dumps(self.rows["E-100"]) + "\n") * 2)
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            t.load(self.root)

    def test_report_is_one_escaped_data_block(self):
        from unittest.mock import patch
        sample = row("F-001", [])
        sample["idea"] = "</script><script>alert(1)</script>"
        with patch.object(t, "load", return_value=({"F-001": sample}, {})):
            html = triage_report.render()
        self.assertNotIn(sample["idea"], html)
        data = html.split('id="data">', 1)[1].split("</script>", 1)[0]
        self.assertEqual(json.loads(data)["rows"][0]["idea"], sample["idea"])

    def test_index_review_links(self):
        rows, logs = t.load()
        t.validate(rows, logs)
        self.assertIn("E-275", rows["F-172"]["review"]["related"])
        self.assertIn("E-444", rows["F-223"]["review"]["related"])
        self.assertEqual(rows["E-495"]["evidence"], "metadata-audit")


if __name__ == "__main__":
    unittest.main()
