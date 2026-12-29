import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import audit_swarm as audit
import test_swarm


class TestAdoption(unittest.TestCase):
    def test_scope_is_case_sensitive_and_requires_a_complete_id(self):
        body = "---\nstatus: open\n---\nHubbard/id_2_extra and Hubbard/id_20, J1J2/square_64_P_0.6."
        claims = {"open": body, "old": body.replace("open", "done"), "released": body.replace("open", "released")}
        self.assertEqual(audit.reservations(claims, {"Hubbard/id_2", "J1J2/square_64_P_0.6"}),
                         {"open": ["J1J2/square_64_P_0.6"]})

    def test_research_dots_do_not_overwrite_leaderboard_stage(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            test_swarm.git(root, "init")
            for d in ("data", "claims", "log", "audit/qdot"):
                (root / d).mkdir(parents=True)
            dot = "QDot2D/harmonic_6_O_3_3_w0.1"
            (root / "data/progress.csv").write_text(f"instance_id,stage\n{dot},unscorable\n")
            (root / "audit/qdot/coverage.csv").write_text(f"instance_id\n{dot}\n")
            (root / "claims/X-dot.md").write_text(f"---\nstatus: open\n---\n{dot}")
            test_swarm.TestLaunch().commit(root)
            result = audit.audit("HEAD", root)
            self.assertEqual(result["untouched_mentions"], {})
            self.assertEqual(list(result["qdot_mentions"].values()), [[dot]])

    def test_snapshot_ignores_work_outside_scope_and_rejects_untracked_claim(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            test_swarm.git(root, "init")
            for d in ("data", "claims", "log"):
                (root / d).mkdir()
            (root / "data/progress.csv").write_text("instance_id,stage\nHubbard/id_2,untouched\n")
            test_swarm.TestLaunch().commit(root)
            (root / "other.txt").write_text("notes")
            self.assertEqual(audit.audit("HEAD", root)["counts"], {})
            path = root / "claims/X-new.md"
            path.write_text("Hubbard/id_2")
            with self.assertRaisesRegex(ValueError, "clean snapshot"):
                audit.audit("HEAD", root)
            test_swarm.TestLaunch().commit(root)
            result = audit.audit("HEAD^", root)
            self.assertEqual(result["counts"], {"new claim to review": 1})
            self.assertEqual(result["untouched_mentions"], {"claims/X-new.md": ["Hubbard/id_2"]})

    def test_joins_and_missing_headers(self):
        fixture = test_swarm.TestReceipts()
        fixture.setUp()
        claims = {"claims/X-test.md": fixture.fill(fixture.claim)}
        logs = {"log/a.md": fixture.fill(fixture.log), "log/b.md": "outcome: unresolved"}
        changed = [("A", "claims/X-test.md"), ("M", "log/a.md"), ("A", "log/b.md")]
        counts, issues = audit.review(changed, claims, logs)
        self.assertEqual(counts, {"new claim OK": 1, "edited log OK": 1, "new log to review": 1})
        self.assertEqual(issues, {"log/b.md": ["missing delimited header"]})
        logs["log/a.md"] = logs["log/a.md"].replace("6x32", "6x16")
        self.assertIn("system differs from claim", audit.review(changed, claims, logs)[1]["log/a.md"])
