"""Offline checks for archived inputs, cache validation and evidence scope."""
import csv
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recheck


class Archive(unittest.TestCase):
    def test_archived_pins(self):
        with recheck.TABLE.open(newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), len({r["pr"] for r in rows}))
        for row in rows:
            self.assertIn(row["code_commit"], row["code_url"])
            for k in ("state_sha256", "weights_sha256", "instance_sha256"):
                self.assertRegex(row[k], r"^[a-f0-9]{64}$")
            for k in ("code_url", "weights_url", "instance_url"):
                self.assertRegex(row[k], r"^https://raw\.githubusercontent\.com/[^/]+/[^/]+/[a-f0-9]{40}/")
        with (recheck.TABLE.parent / "kernels.csv").open(newline="") as f:
            replay = {(r["pr"], r["weights_sha256"]) for r in csv.DictReader(f)
                      if r["snapshot"] == "open" and r["old_pass"] == "False" and r["new_pass"] == "True"}
        expected = {(r["pr"], r["weights_sha256"]) for r in rows if r["instance"].startswith("HEG2D/")}
        self.assertEqual(replay, expected)

    def test_dirty_cached_files_never_start_a_pair(self):
        with tempfile.TemporaryDirectory() as td, patch("urllib.request.urlopen") as fetch:
            d = Path(td)
            (d / "state.py").write_text("def build(): pass")
            (d / "instance.json").write_text(json.dumps(dict(instance_id="test")))
            (d / "params.npz").write_bytes(b"fixture")
            row = dict(framework="jax", instance="test", entry="build", code_commit="a"*40,
                       code_url="", weights_url="weights.npz", instance_url="",
                       state_sha256=recheck.digest(d / "state.py"), weights_sha256=recheck.digest(d / "params.npz"),
                       instance_sha256=recheck.digest(d / "instance.json"))
            self.assertIn("jax:" + str(d.resolve() / "state.py") + ":build", recheck.inputs(row, d))
            for f in d.iterdir():
                orig = f.read_bytes()
                f.write_bytes(orig + b"x")
                with self.assertRaises(ValueError):
                    recheck.inputs(row, d)
                f.write_bytes(orig)
            fetch.assert_not_called()

    def test_bad_download_does_not_poison_cache(self):
        with tempfile.TemporaryDirectory() as td, patch("urllib.request.urlopen") as fetch:
            fetch.return_value.__enter__.return_value.read.return_value = b"incomplete"
            d = Path(td)
            with self.assertRaises(ValueError):
                recheck.materialize(d, "state.py", "https://raw.githubusercontent.com/jjoshua2/open-problems/test", "0"*64)
            self.assertFalse((d / "state.py").exists())


if __name__ == "__main__":
    unittest.main()
