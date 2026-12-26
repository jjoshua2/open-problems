"""Check warm-up boundaries, accelerator history and the pin selected by --q04."""
import csv
import importlib.util
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recheck


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


class Checkpoints(unittest.TestCase):
    def test_retained_replay_uses_both_archived_seeds(self):
        import audit_queue as q
        def select(name):
            return [r for r in read(q.HERE / name) if r["pr"] == "39"]
        full = select("production.csv")
        steps = select("tuning.csv")
        self.assertEqual(q.retained_matches(full, "fixed", steps), 2)
        self.assertEqual(q.retained_matches(full, "old", steps), 0)
        one = next(r for r in full if r["kernel"] == "fixed")
        with self.assertRaises(ValueError):
            q.retained_matches([one, one], "fixed", steps)
        one["archived_energy"] = "0"
        with self.assertRaises(ValueError):
            q.retained_matches(full, "fixed", steps)

    def test_queue_preserves_history_and_incomplete_runs(self):
        import audit_queue as q
        rows_by_pr = {r["pr"]: r for r in q.checklist()}
        self.assertEqual(sum(r["group"] == "original open" for r in rows_by_pr.values()), 44)
        self.assertEqual({n for n, r in rows_by_pr.items() if r["group"] == "earlier capped"},
                         {"40", "93", "130", "139"})
        self.assertIn("--q04", rows_by_pr["40"]["reproduce"])
        self.assertNotIn("--q04", rows_by_pr["85"]["reproduce"])
        self.assertNotEqual(rows_by_pr["40"]["checkpoint_sha256"], recheck.checkpoint(40)["weights_sha256"])
        row = recheck.checkpoint(85)
        failed = json.loads((q.HERE / "85-pair.json").read_text())
        self.assertEqual(q.check_attempt(row, failed), "failed")
        with self.assertRaises(ValueError):
            q.check_attempt(row, dict(failed, status="passed"))
        with self.assertRaises(ValueError):
            q.check_attempt(recheck.checkpoint(64), failed)

    def test_q04_pins_are_unambiguous(self):
        cards = read(recheck.Q04.parent / "accelerated.csv")
        older = {r["pr"]: r for r in read(recheck.PREVIOUS)}
        self.assertEqual(len({x["pr"] for x in cards}), len(cards))
        self.assertTrue(older.keys() <= {x["pr"] for x in cards})
        for card in cards:
            n = card["pr"]
            current = recheck.checkpoint(n)
            run = recheck.checkpoint(n, q04=True)
            self.assertEqual(run["instance"], card["instance"])
            self.assertEqual(current["weights_sha256"] != run["weights_sha256"], n in older)
            for row in (current, run):
                self.assertIn(row["code_commit"], row["code_url"])
                self.assertRegex(row["code_commit"], "^[0-9a-f]{40}$")
                for name in ("state_sha256", "weights_sha256", "instance_sha256"):
                    self.assertRegex(row[name], "^[0-9a-f]{64}$")
                for name, sha in json.loads(row.get("adjacent_files", "{}")).items():
                    self.assertTrue(name.endswith(".py") and name[:-3].isidentifier())
                    self.assertRegex(sha, "^[0-9a-f]{64}$")
        self.assertEqual(recheck.checkpoint(40, q04=True)["category"], "capped-sjb")
        self.assertEqual(recheck.checkpoint(40)["category"], "q04-accelerated")
        with self.assertRaises(ValueError):
            recheck.checkpoint(85, q04=True)

    def test_archive_rejects_stale_combination_and_short_warmup(self):
        import audit_queue as q
        row = recheck.checkpoint(64)
        for key, value in (("energy_per_site", 0.), ("n_burn", 1), ("n_chains", 1)):
            pair = json.loads((q.HERE / "64-pair.json").read_text())
            self.assertEqual(q.check_attempt(row, pair), "passed")
            pair["first.json"][key] = value
            with self.assertRaises(ValueError):
                q.check_attempt(row, pair)
        pair = json.loads((q.HERE / "64-pair.json").read_text())
        for name in ("entry.json", "summary.json"):
            pair[name]["sigma_per_site"] *= .5
        with self.assertRaises(ValueError):
            q.check_attempt(row, pair)


@unittest.skipUnless(importlib.util.find_spec("numpy"), "requires numpy")
class Tuning(unittest.TestCase):
    def test_early_windows_use_one_fixed_late_reference(self):
        from spin_sensitivity import contrast
        import numpy as np
        import tempfile
        with tempfile.TemporaryDirectory() as root:
            a, b = Path(root) / "short", Path(root) / "long"
            x = np.ones((1, 8, 2), dtype=int)
            for folder, scale in ((a, 1), (b, 2)):
                folder.mkdir()
                for block in range(2):
                    np.savez(folder / f"b{block}.npz", x=x,
                             eloc=8. * scale * np.arange(8).reshape(1, 8))
            r = contrast(a, b, draws=4, offset=4)
            self.assertEqual(r["short_mean"], 5.5)
            self.assertEqual(r["long_mean"], 3.)
            self.assertEqual(r["chain_differences"], [2.5, 2.5])
            with self.assertRaises(ValueError):
                contrast(a, b, draws=4, offset=5)
            with self.assertRaises(ValueError):
                contrast(a, b, draws=4, offset=-1)

    def test_spin_influence_and_leave_one_out(self):
        from audit_spin_repeats import concentration
        stats = concentration([[1, 1], [1, 5]])
        self.assertEqual(stats["largest_squared_share"], .75)
        self.assertEqual(stats["max_leave_one_draw_change"], 1.)
        self.assertIsNone(concentration([[7, 7]])["largest_squared_share"])
        with self.assertRaises(ValueError):
            concentration([[1, float("nan")]])

    def test_delete_matching_chains(self):
        from hubbard_sensitivity import paired_change
        def example(burn, values, weights):
            mean = sum(x*w for x, w in zip(values, weights)) / sum(weights)
            return dict(plan=dict(chains=3, reweight_target=True, burn=burn),
                        estimator=dict(mean=mean, per_chain=values),
                        check=dict(weight_sum_by_chain=weights))
        short = example(1, [1, 2, 3], [1, 1, 1])
        same_shift = example(256, [2, 3, 4], [1, 1, 1])
        result = paired_change(short, same_shift)
        self.assertAlmostEqual(result["short_minus_long"], -1)
        self.assertAlmostEqual(result["paired_jackknife_se"], 0)
        # Leave-one-out differences are -1/6, -1/3 and 0.
        result = paired_change(short, example(256, [1, 2, 3], [1, 1, 2]))
        self.assertAlmostEqual(result["short_minus_long"], -.25)
        self.assertAlmostEqual(result["paired_jackknife_se"] ** 2, 1/27)
        with self.assertRaises(ValueError):
            paired_change(short, short)

    def test_same_draws_use_phase_wrap_and_per_particle_units(self):
        import numpy as np
        from heg_sensitivity import on_same_draws
        new = {"logpsi": np.array([1 + 1j*np.pi, 2]), "kinetic": np.array([-1., 3.])}
        result = on_same_draws(new, np.array([3 - 1j*np.pi, 4]), np.array([3., 1.]), 2)
        self.assertEqual(result["log_abs_range"], 0.)
        self.assertAlmostEqual(result["phase_max"], 0.)
        self.assertEqual(result["kinetic_mean_per_e"], .5)
        self.assertAlmostEqual(result["kinetic_rms_per_e"], np.sqrt(2.5))
        with self.assertRaises(ValueError):
            on_same_draws(new, new["logpsi"], np.array([0., np.nan]), 2)

    def test_history_takes_full_chunks(self):
        from replay_tuning import historical_moves
        self.assertEqual(historical_moves(57, 2000), 2000)
        self.assertEqual(historical_moves(102, 2040), 2050)
        self.assertEqual(historical_moves(113, 2260), 2300)
        with self.assertRaises(ValueError):
            historical_moves(113, 2300)

    def test_production_match_checks_uncertainty_and_retention(self):
        from replay_tuning import compare_estimates
        card = dict(n_chains=128, n_steps=512, n_samples=65536,
                    energy_per_site=-.015, sigma_per_site=1e-7, variance_total=.002)
        self.assertTrue(compare_estimates(card, dict(card))["matches"])
        for field in ("energy_per_site", "variance_total", "sigma_per_site"):
            result = compare_estimates(card, dict(card, **{field: card[field] + 1e-10}))
            self.assertFalse(result["matches"])
        with self.assertRaises(ValueError):
            compare_estimates(card, dict(card, n_samples=8192))
        with self.assertRaises(ValueError):
            compare_estimates(card, dict(card, sigma_per_site=float("nan")))

    def test_steps_from_cards(self):
        from audit_tuning import check_step
        rows = read(recheck.Q04.parent / "burn_lengths.csv")
        self.assertEqual(len(rows), 2 * len(read(recheck.Q04.parent / "accelerated.csv")))
        self.assertEqual(len({(r["pr"], r["seed"]) for r in rows}), len(rows))
        for row in rows:
            card = recheck.check(recheck.ROOT / row["scorecard"], row["scorecard_sha256"])
            record = json.loads(card.read_text())
            for k, v in check_step(record).items():
                self.assertEqual(str(v), row[k])
            self.assertEqual(row["state_hash"], record["state_hash"])
            ck = recheck.checkpoint(row["pr"], q04=True)
            self.assertEqual(row["matched_checkpoint_sha256"], ck["weights_sha256"])
            self.assertEqual(row["matched_code_commit"], ck["code_commit"])
            if row["pr"] in ("39", "115"):
                self.assertEqual(row["would_continue"] == "True", row["pr"] == "115")
        with self.assertRaises(ValueError):
            check_step(dict(record, step_bohr=float("nan")))
        with self.assertRaises(ValueError):
            check_step(dict(record, variant="second"))


if __name__ == "__main__":
    unittest.main()
