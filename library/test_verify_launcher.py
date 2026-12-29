"""Run with python library/test_verify_launcher.py from the research index. Uses local Git only."""
import os
from pathlib import Path
import io
import shutil
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import verify
import sync_verifier


class Launcher(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()

    def test_offline_pin_and_modified_files(self):
        expected = verify.bundle_revision()
        bundle = self.root / "verifier"
        shutil.copytree(verify.BUNDLE, bundle)
        with patch.object(verify, "BUNDLE", bundle):
            self.assertEqual(verify.bundle_revision(), expected)
            extra = bundle / "qrec_verify" / "extra.py"
            extra.touch()
            with self.assertRaises(SystemExit):
                verify.bundle_revision()
            extra.unlink()
            (bundle / "op_verify.py").write_text("changed")
            with self.assertRaises(SystemExit):
                verify.bundle_revision()
            with self.assertRaises(SystemExit):
                sync_verifier.write({"op_verify.py": b"replacement"}, bundle)

    def test_automatic_data_routing(self):
        self.assertFalse(verify.needs_fixture(["score", "--help"]))
        for cmd in ("ed-gate", "lower-bind", "lower-check"):
            self.assertTrue(verify.needs_fixture([cmd]))
        f = self.root / "instance.json"
        f.write_text('{"model":"Hubbard"}')
        self.assertFalse(verify.needs_fixture(["pair", "--instance-file", str(f)]))
        f.write_text('{"model":"Impurity"}')
        self.assertTrue(verify.needs_fixture(["pair", "--instance-file=" + str(f)]))

    def test_default_impurity_pair_uses_released_driver_and_hamiltonian(self):
        inst = self.root / "instance.json"
        inst.write_text('{"model":"Impurity"}')
        args = ["--instance-file", str(inst), "--mps", "state.h5", "--dir", "new"]
        with patch.object(verify, "checkout", return_value=self.root) as fetch, \
             patch.object(verify.os, "execv") as run:
            verify.main(["pair", *args])
            fetch.assert_called_once_with("jjoshua2/verifier", verify.bundle_revision())
            run.assert_called_once_with(sys.executable,
                                        [sys.executable, "-u", str(self.root / "run_pair.py"), *args])

    def test_impurity_preview_is_explicit_and_uses_its_own_pair_driver(self):
        f = self.root / "instance.json"
        f.write_text('{"model":"Impurity"}')
        args = ["--instance-file=" + str(f), "--mps", "a.h5", "--no-mps-variance", "--dir", "fresh"]
        with patch.object(verify, "checkout", return_value=self.root) as fetch, \
             patch.object(verify.os, "execv") as run:
            verify.main(["--impurity-preview", "pair", *args])
            fetch.assert_called_once_with("jjoshua2/verifier", verify.IMPURITY_PREVIEW)
            run.assert_called_once_with(sys.executable,
                                       [sys.executable, "-u", str(self.root / "run_pair.py"), *args])
            fetch.reset_mock()
            f.write_text('{"model":"Hubbard"}')
            for command in ("pair", "score", "--upstream"):
                with self.assertRaises(SystemExit):
                    verify.main(["--impurity-preview", command, *args])
            fetch.assert_not_called()
            self.assertNotEqual(verify.IMPURITY_PREVIEW, verify.bundle_revision())

    def test_cache_uses_exact_commit_and_rejects_dirty_checkout(self):
        src = self.root / "repo"
        src.mkdir()
        verify.git(src, "init", "--quiet")
        file = src / "example"
        for value in ("pin", "later"):
            file.write_text(value)
            verify.git(src, "add", "example")
            verify.git(src, "-c", "user.name=Test", "-c", "user.email=test@example.invalid",
                       "-c", "commit.gpgsign=false", "commit", "--quiet", "-m", value)
        pin = verify.git(src, "rev-parse", "HEAD^")
        env = {"QMBL_VERIFIER_CACHE": str(self.root / "cache"),
               "GIT_CONFIG_COUNT": "1", "GIT_CONFIG_KEY_0": f"url.{src.as_uri()}.insteadOf",
               "GIT_CONFIG_VALUE_0": "https://github.com/fixture/only.git",
               "GIT_ALLOW_PROTOCOL": "file"}
        with patch.dict(os.environ, env):
            path = verify.checkout("fixture/only", pin)
            self.assertEqual((path / "example").read_text(), "pin")
            self.assertEqual(path, verify.checkout("fixture/only", pin))
            (path / "example").write_text("changed")
            with self.assertRaises(SystemExit):
                verify.checkout("fixture/only", pin)

    def test_separate_upstream_environment(self):
        (self.root / "requirements.txt").write_text("# comment\nnetket==3.22.4  # stable\n")
        with patch.object(verify.metadata, "version", return_value="3.23.0"):
            with self.assertRaises(SystemExit):
                verify.check_upstream_environment(self.root)
        with patch.object(verify.metadata, "version", return_value="3.22.4"):
            verify.check_upstream_environment(self.root)

    def test_short_score_reminder_preserves_all_arguments(self):
        args = ["score", "--min-samples", "8192", "--out", "short.json"]
        with patch.object(verify.os, "execv") as run, patch("sys.stderr", new_callable=io.StringIO) as log:
            verify.main(args)
            self.assertIn("actual n_samples", log.getvalue())
            run.assert_called_once_with(sys.executable, [sys.executable, "-u", str(verify.BUNDLE / "op_verify.py"), *args])


if __name__ == "__main__":
    unittest.main()
