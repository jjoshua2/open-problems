"""Offline checks of the actual spin sweeps and full fixed-seed control pairs."""
import importlib.util
import json
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recheck

HERE = recheck.Q04.parent
VERSION = "401432872cd9e4d9f1a6654582cfa901fca30089"


class SpinBatches(unittest.TestCase):
    def test_large_sweeps_are_diagnostics(self):
        report = json.loads((HERE / "spin_batches.json").read_text())
        self.assertTrue(report["diagnostic_only"])
        self.assertFalse(report["claim_ready"])
        self.assertEqual(set(report["cases"]), {"183", "343", "344"})
        for pr, sites in ((183, 64), (343, 216), (344, 128)):
            case = report["cases"][str(pr)]
            pin = recheck.checkpoint(pr)
            self.assertEqual(case["instance"], pin["instance"])
            self.assertEqual(case["files"], {"state.py": pin["state_sha256"],
                            "params.npz": pin["weights_sha256"], "instance.json": pin["instance_sha256"]})
            self.assertTrue(case["diagnostic_only"])
            self.assertFalse(case["claim_ready"])
            self.assertNotIn("energy_per_site", case)
            self.assertEqual(case["seed"], 82420000 + pr)
            self.assertEqual([case[k] for k in ("chains", "replicas", "proposals", "batch", "checked",
                                                "sweeps", "sweep_size")], [256, 16, 4096, 32, 32, 1, sites])
            self.assertTrue(0 < case["bounded_temporary_bytes"] < case["full_temporary_bytes"])
            sweep = case["sweep_check"]
            self.assertEqual((sweep["batch"], sweep["n"], sweep["pass"]), (32, 256, True))
            for measurement in (case, sweep):
                self.assertTrue(0 <= measurement["max_diff"] <= 1e-8)

    def test_full_controls_and_independent_periodic_chain_energy(self):
        for pr, h in ((67, 2), (68, 0.5)):
            pin = recheck.checkpoint(pr)
            data = json.loads((HERE / f"spin-control-{pr}.json").read_text())
            passed = pr == 67
            self.assertEqual((data["status"], data["exit_code"]), ("passed", 0) if passed else ("failed", 1))
            summary, plan = data["summary.json"], data["plan.json"]
            self.assertEqual(plan["instance_id"], pin["instance"])
            seeds = [19390001 + pr * 100, 19390002 + pr * 100]
            self.assertEqual(plan["seeds"], seeds)
            self.assertEqual(plan["mode"], "research")
            meta = plan["provenance"]
            self.assertEqual(meta["state_file_sha256"], pin["state_sha256"])
            self.assertEqual(meta["checkpoint_sha256"], pin["weights_sha256"])
            self.assertEqual(meta["verifier_commit"], VERSION)
            self.assertEqual(meta["spin_batch"], 32)
            self.assertIsNone(meta["spin_chains"])
            self.assertIsNone(meta["spin_burn"])
            self.assertEqual(summary["passed"], passed)
            if passed:
                self.assertEqual(summary["warnings"], [[], []])
                self.assertFalse(summary["exact_check"]["below"])
            else:
                self.assertEqual(summary["failed_stage"], "second")
                self.assertEqual(summary["failed_checks"], ["rhat", "acceptance"])
                self.assertNotIn("entry.json", data)
                self.assertNotIn("energy_per_site", summary)
            # The ground state of each eight-site periodic ferromagnetic chain
            # is in the even sector, with half-odd-integer fermion momenta.
            exact = -math.fsum(math.sqrt(1 + h*h - 2*h*math.cos((2*k+1)*math.pi/8))
                               for k in range(8)) / 8
            if passed:
                self.assertAlmostEqual(summary["energy_per_site"], exact, delta=1e-14)
                self.assertEqual(summary["sigma_per_site"], 0)
            for i, (variant, chains, blocks) in enumerate((("first", 256, 16), ("second", 1024, 4))):
                card = data[variant + ".json"]
                self.assertEqual(card["research"], meta)
                self.assertEqual((card["variant"], card["seed"]), (variant, seeds[i]))
                self.assertIn("single flips", card["sampler"])
                self.assertTrue(card["full_budget"] and card["repeat_check"]["pass"])
                self.assertEqual(card["qualified"], passed or i == 0)
                self.assertEqual(card["evidence"], "research")
                self.assertEqual((card["n_chains"], card["n_burn"], card["n_samples"]), (chains, 4096, 65536))
                self.assertAlmostEqual(card["energy_per_site"], exact, delta=1e-14)
                self.assertEqual(card["sigma_per_site"], 0)
                self.assertEqual(len(card["kernel_checks"]), blocks)
                for j, check in enumerate(card["kernel_checks"]):
                    test = check["spin_batch"]
                    self.assertEqual(check["when"], f"block {j}")
                    self.assertTrue(check["pass"] and test["pass"])
                    self.assertEqual((test["n"], test["batch"]), (4 if j else 32, 32))
                    self.assertTrue(0 <= test["max_diff"] <= 1e-8)

    def test_failed_control_is_reproduced_without_batching(self):
        a = json.loads((HERE / "spin-control-68.json").read_text())
        b = json.loads((HERE / "spin-control-68-default.json").read_text())
        self.assertEqual(b["exit_code"], 1)
        self.assertFalse(b["summary.json"]["passed"])
        self.assertNotIn("entry.json", b)
        self.assertEqual(b["summary.json"]["failed_checks"], ["rhat", "acceptance"])
        for key in ("first.json", "second.json"):
            ca, cb = a[key], b[key]
            self.assertEqual(ca["research"].pop("spin_batch"), 32)
            for check in ca["kernel_checks"]:
                self.assertTrue(check.pop("spin_batch")["pass"])
            for c in (ca, cb):
                c.pop("wall_s")
            self.assertEqual(ca, cb)
        self.assertEqual(b["second.json"]["values"]["chains_frozen_last_quarter"], 200)

    @unittest.skipUnless(importlib.util.find_spec("scipy"), "requires scipy")
    def test_exact_ising_mobility_predictions(self):
        from exact_ising_mixing import analyze
        for pr in (67, 68):
            pair = json.loads((HERE / f"spin-control-{pr}.json").read_text())
            control = json.loads((HERE / f"spin-exact-{pr}.json").read_text())
            self.assertTrue(control["diagnostic_only"])
            self.assertFalse(control["claim_ready"])
            self.assertEqual(control["verifier"], VERSION)
            meta = pair["plan.json"]["provenance"]
            for k, name in (("instance", "instance_sha256"), ("state", "state_file_sha256"),
                            ("checkpoint", "checkpoint_sha256")):
                self.assertEqual(control[k], meta[name])
            result = analyze(control["logpsi"], 2. if pr == 67 else 0.5)
            self.assertLess(result["residual_norm"], 1e-11)
            self.assertAlmostEqual(result["exact_total"], pair["second.json"]["energy_total"], delta=1e-12)
            for name in ("aligned_probability", "stationary_change_fraction", "stationary_frozen_mean",
                         "second_eigenvalue", "relaxation_sweeps"):
                self.assertAlmostEqual(result[name], control[name], delta=1e-7)
            self.assertEqual(result["stationary_frozen_central_95"], control["stationary_frozen_central_95"])
            for label, val in result["stationary_split_64"].items():
                self.assertAlmostEqual(val, control["stationary_split_64"][label], delta=1e-8)
            tampered = control["logpsi"].copy()
            tampered[1] += 0.01
            with self.assertRaises(ValueError):
                analyze(tampered, control["field"])


if __name__ == "__main__":
    unittest.main()
