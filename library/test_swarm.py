"""Exercise the actual launch prompt and templates using local Git repositories."""
import json
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
import unittest

import triage


def run(*args, cwd, check=True):
    return subprocess.run(args, cwd=cwd, text=True, capture_output=True, check=check)


def git(repo, *args):
    return run("git", *args, cwd=repo).stdout.strip()


class TestLaunch(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name)
        self.origin = self.base / "index"
        self.origin.mkdir()
        git(self.origin, "init", "-b", "research-index")
        for path in ("start.sh", "AGENTS.md", "library/triage.py", "verify.py",
                     "claims/TEMPLATE.md", "log/TEMPLATE.md"):
            (self.origin / path).parent.mkdir(exist_ok=True)
            shutil.copyfile(triage.ROOT / path, self.origin / path)
        shutil.copytree(triage.ROOT / "verifier", self.origin / "verifier")
        self.commit(self.origin)
        self.worker = self.clone("first worker")

    def clone(self, name):
        worker = self.base / name
        git(self.base, "clone", "--depth", "1", self.origin.as_uri(), str(worker))
        return worker

    def commit(self, repo):
        git(repo, "add", ".")
        git(repo, "-c", "user.name=Test", "-c", "user.email=test@example.org",
            "-c", "commit.gpgsign=false", "commit", "-m", "test snapshot")

    def launch(self, worker, check=True):
        return run("sh", worker / "start.sh", "--json", cwd=self.base, check=check)

    def test_each_worker_picks_up_policy_at_its_next_start(self):
        other = self.clone("second")
        old = json.loads(self.launch(self.worker).stdout)
        self.assertEqual(old["instructions"], (self.origin / "AGENTS.md").read_text())
        (self.origin / "AGENTS.md").write_text("Changed guidance\n")
        self.commit(self.origin)
        new = json.loads(self.launch(other).stdout)
        self.assertEqual(new["instructions"], "Changed guidance\n")
        self.assertEqual(new["index_commit"], git(self.origin, "rev-parse", "HEAD"))
        self.assertEqual(new["pins"]["research-stable"], (self.origin / "verifier/REVISION").read_text().strip())
        self.assertRegex(new["pins"]["upstream"], r"^[0-9a-f]{40}$")
        self.assertEqual(old["index_commit"], git(self.worker, "rev-parse", "HEAD"))
        self.assertEqual(new, json.loads(self.launch(self.worker).stdout))
        text = run("sh", self.worker / "start.sh", cwd=self.base).stdout
        self.assertIn("Changed guidance", text)
        self.assertIn(new["index_commit"], text)

    def test_poll_reports_changes_without_touching_active_work(self):
        old = git(self.worker, "rev-parse", "HEAD")
        local = self.worker / "AGENTS.md"
        local.write_text("in progress")
        (self.origin / "AGENTS.md").write_text("updated policy")
        (self.origin / "verifier/REVISION").write_text("a" * 40)
        self.commit(self.origin)
        out = run("sh", self.worker / "start.sh", "--check", cwd=self.base).stdout
        for value in (old, git(self.origin, "rev-parse", "HEAD"), "AGENTS.md", "verifier/REVISION"):
            self.assertIn(value, out)
        self.assertEqual(old, git(self.worker, "rev-parse", "HEAD"))
        self.assertEqual(local.read_text(), "in progress")
        self.assertNotEqual(self.launch(self.worker, False).returncode, 0)

    def test_poll_distinguishes_routine_claim_from_policy(self):
        (self.origin / "claims/task.md").write_text("assignment")
        self.commit(self.origin)
        out = run("sh", self.worker / "start.sh", "--check", cwd=self.base).stdout
        self.assertIn("No tracked policy", out)
        self.assertFalse((self.worker / "claims/task.md").exists())

    def test_never_mutate_work_branch_or_local_edits(self):
        git(self.worker, "checkout", "-b", "experiment")
        self.assertNotEqual(self.launch(self.worker, False).returncode, 0)
        git(self.worker, "checkout", "research-index")
        work = self.worker / "AGENTS.md"
        work.write_text("local changes")
        self.assertNotEqual(self.launch(self.worker, False).returncode, 0)
        self.commit(self.worker)
        self.assertNotEqual(self.launch(self.worker, False).returncode, 0)
        self.assertEqual(work.read_text(), "local changes")

    def test_reject_bad_verifier_bundle(self):
        (self.origin / "verifier/REVISION").write_text("0" * 40)
        self.commit(self.origin)
        result = self.launch(self.worker, False)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(result.stdout, "")
        self.assertIn("REVISION", result.stderr)


class TestReceipts(unittest.TestCase):
    def setUp(self):
        self.claim = (triage.ROOT / "claims/TEMPLATE.md").read_text()
        self.log = (triage.ROOT / "log/TEMPLATE.md").read_text()

    def fill(self, text):
        values = dict(item="X-test", claimed="2026-12-29T11:30Z", index_commit="a" * 40,
                      system="Hubbard 6x32", method="stripe shift", date="2026-12-29",
                      effort="high", kind="idea", outcome="failed", evidence="own sampling",
                      control="passed exact small-cell test", comparison="loss 6 SE vs 3 SE gate",
                      baseline="frozen parent", retry="fix the parent")
        return re.sub(r"^(\w+): <.*>$", lambda m: m[1] + ": " + values.get(m[1], "example"), text, flags=re.M)

    def test_templates_are_not_results(self):
        self.assertTrue(triage.check_log(self.log))
        self.assertTrue(triage.check_claim(self.claim, "TEMPLATE"))
        claim = self.fill(self.claim)
        self.assertEqual(triage.check_claim(claim, "X-test"), [])
        self.assertTrue(triage.check_claim(claim, "X-someone-else"))
        for bad in ("status: open\nstatus: released", "status: typo", "status: <open>"):
            self.assertTrue(triage.check_claim(claim.replace("status: open", bad), "X-test"))

    def test_check_final_log_against_assignment(self):
        claim, log = self.fill(self.claim), self.fill(self.log)
        self.assertEqual(triage.check_log(log, claim), [])
        for key in ("item", "index_commit", "system", "method", "evaluator", "artifacts"):
            self.assertTrue(triage.check_log(log.replace(key + ":", "# " + key + ":"), claim))
        for old, new in (("stripe shift", "other"), ("6x32", "6x16"), ("a" * 40, "b" * 40),
                         ("own sampling", "none"), ("passed", "skipped"), ("own sampling", "full x2")):
            self.assertTrue(triage.check_log(log.replace(old, new), claim))
        blocked = log.replace("failed", "unresolved").replace("own sampling", "none").replace("passed", "skipped")
        self.assertFalse(triage.check_log(blocked, claim))

    def test_different_filenames_same_scope(self):
        with TemporaryDirectory() as tmp:
            here = Path(tmp)
            claim = self.fill(self.claim)
            path = here / "X-test.md"
            path.write_text(claim)
            other = here / "X-other.md"
            for status in ("open", "paused", "claimed", "done", "released"):
                other.write_text(claim.replace("X-test", "X-other").replace("6x32", "6×32")
                                 .replace("open", status))
                self.assertEqual(bool(triage.check_overlap(path, claim)), status not in ("done", "released"))
            other.write_text(claim.replace("stripe shift", "another approach"))
            self.assertEqual(triage.check_overlap(path, claim), [])


if __name__ == "__main__":
    unittest.main()
