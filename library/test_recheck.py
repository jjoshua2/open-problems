"""Offline checks for archived inputs, cache validation and evidence scope."""
import csv
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recheck


class Archive(unittest.TestCase):
    @unittest.skipUnless(importlib.util.find_spec("numpy"), "requires numpy")
    def test_blocks_can_expose_a_small_between_chain_error(self):
        import numpy as np
        from spin_sensitivity import error_estimates
        # Equal chain means can hide large differences between time blocks.
        data = np.array([[1.]*4 + [-1.]*4, [-1.]*4 + [1.]*4])
        r = error_estimates(data)
        self.assertEqual(r["se_between_chains"], 0)
        self.assertAlmostEqual(r["se_by_block_size"]["4"], 1 / np.sqrt(3))
        self.assertEqual(r["sensitivity_scale"], r["se_by_block_size"]["4"])
        with self.assertRaises(ValueError):
            error_estimates([[1., np.nan], [2., 2.]])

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
                      if r["snapshot"] in ("open", "closed") and r["old_pass"] == "False" and r["new_pass"] == "True"}
        expected = {(r["pr"], r["weights_sha256"]) for r in rows if r["instance"].startswith("HEG2D/")}
        self.assertEqual(replay, expected)
        hosts = {r["pr"]: r for r in rows if r["framework"] == "python"}
        pins = json.loads((recheck.TABLE.parent / "host_sources.json").read_text())
        self.assertEqual(set(hosts), set(pins))
        for pr, pin in pins.items():
            self.assertEqual(pin["commit"], hosts[pr]["code_commit"])
            names = [Path(p).name for p in pin["sources"]]
            self.assertIn("cbf.cpp", names)
            self.assertEqual(len(names), len(set(names)))
            for sha in pin["sources"].values():
                self.assertRegex(sha, r"^[a-f0-9]{64}$")

    def test_host_inputs_are_checked_on_reuse(self):
        with tempfile.TemporaryDirectory() as td, patch("urllib.request.urlopen") as fetch:
            d = Path(td)
            src = b"// Example C++ source"
            fetch.return_value.__enter__.return_value.read.return_value = src
            f = d / "fixture.cpp"
            f.write_bytes(src)
            pins = {"123": {"commit": "a"*40, "sources": {"research/cbf.cpp": recheck.digest(f)}}}
            (d / "host_sources.json").write_text(json.dumps(pins))
            url = "https://raw.githubusercontent.com/jjoshua2/open-problems/" + "a"*40 + "/"
            r = dict(pr="123", code_commit="a"*40)
            with patch.object(recheck, "TABLE", d / "checkpoints.csv"):
                recheck.host_sources(r, d, url, None)
                self.assertEqual((d / "cbf.cpp").read_bytes(), src)
                fetch.assert_called_once_with(url + "research/cbf.cpp", timeout=180)
                (d / "cbf.cpp").write_bytes(src + b"x")
                with self.assertRaises(ValueError):
                    recheck.host_sources(r, d, url, None)
                with self.assertRaises(ValueError):
                    recheck.host_sources(dict(r, code_commit="b"*40), d, url, None)

    def test_reject_nested_cache_names(self):
        for name in ["../p", "/absolute", "..", "bad/x", ""]:
            with self.assertRaises(ValueError):
                recheck.materialize(Path("."), name, "", "0"*64)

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
