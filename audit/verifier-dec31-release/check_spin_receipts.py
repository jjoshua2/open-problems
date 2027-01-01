"""Integration tests with the frozen flag workflow. Pass its verifier directory."""
import copy
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

import numpy as np

from read_receipts import RUNS
from spin_receipts import inspect

sys.path.insert(0, str(Path(sys.argv.pop(1)).resolve()))
from qrec_verify import research, spin_watch, stats


def fixture(path, variant, stop):
    # No sampling. Exercise the frozen observer on synthetic complex totals.
    nc = 256 if variant == "first" else 1024
    rng = np.random.default_rng(921)
    vs = SimpleNamespace(sampler=SimpleNamespace(n_chains=nc), sampler_state=None)
    meta = {"fixture": True}
    identity = dict(instance_id="Heisenberg/pyrochlore-2x2x2_128_P", seed=20310344, variant=variant)
    w = spin_watch.SpinWatch(path, meta)
    w.data.update(identity)
    w.begin(vs, identity["seed"], 4096, 2.65*3600, 65536, lambda _: None)
    w.burn(4, 4, 2., 2.)
    card = dict(identity, research=meta, n_chains=nc, budget_samples=65536)
    if stop:
        card.update(incomplete=True, qualified=False, n_burn=4, n_steps=0, n_samples=0, stop="time_cap_in_burn_in")
        card.update(w.finish(vs, card["stop"], incomplete=True))
    else:
        w.burn(4096, 4092, 10., 12.)
        blocks = []
        for i in range(65536//(16*nc)):
            b = -241. + .25*i + rng.standard_normal((nc, 16)) + 1j*rng.standard_normal((nc, 16))
            if i == 0:
                b[0, 0] += 140.
            blocks.append(b)
            w.block(blocks, 512, wall=13.+i)
        card.update(w.finish(vs, "target"))
        diag = stats.diagnose(np.concatenate(blocks, axis=1), per_site_divisor=512)
        card.update(n_samples=65536, n_steps=65536//nc, n_burn=4096, stop="budget", values=diag.values,
                    energy_per_site=diag.mean/512, variance_total=diag.variance)
    return card, json.loads(path.read_text())


class PassiveSpin(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if research.source_digest() != RUNS["flags"][1]:
            raise ValueError("need the 50ee1029 source tree")

    def test_samplers(self):
        with TemporaryDirectory() as tmp:
            for label, count in (("first", 16), ("second", 4)):
                card, data = fixture(Path(tmp)/label, label, False)
                out = inspect(344, card, data)
                self.assertEqual(out["spin_blocks"], count)
                self.assertEqual(out["spin_earliest_warning_block"], 1)
                self.assertLess(abs(out["spin_mean_residual"]), 1e-14)
                self.assertLess(abs(out["spin_real_variance_residual"]), 1e-12)
                self.assertEqual(inspect(344, card, None)["spin_report"], "missing")

    def test_stop_does_not_create_an_estimate(self):
        with TemporaryDirectory() as tmp:
            card, data = fixture(Path(tmp)/"first", "first", True)
            out = inspect(344, card, data)
            self.assertEqual((out["spin_report"], out["spin_blocks"]), ("incomplete", 0))
            self.assertEqual(out["spin_mean_residual"], "")

    def test_changes(self):
        with TemporaryDirectory() as tmp:
            card, data = fixture(Path(tmp)/"first", "first", False)
            for keys, value in [
                (("seed",), 0), (("mode",), "screen"), (("burn", 1, "sweeps"), 4095),
                (("blocks", 0, "samples"), 12), (("blocks", 0, "warnings"), ["new"]),
                (("blocks", 0, "block_groups", "random", "mean"), 0.),
                (("blocks", 1, "block_groups", "random", "variance"), 0.),
                (("tail_stability", "samples"), 123),
            ]:
                bad = copy.deepcopy(data)
                x = bad
                for key in keys[:-1]:
                    x = x[key]
                x[keys[-1]] = value
                with self.subTest(keys=keys), self.assertRaises(ValueError):
                    inspect(344, card, bad)


if __name__ == "__main__":
    unittest.main()
