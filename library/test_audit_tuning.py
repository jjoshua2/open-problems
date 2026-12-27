"""Check warm-up boundaries, accelerator history and the pin selected by --q04."""
import csv
import importlib.util
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recheck


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


class Checkpoints(unittest.TestCase):
    def test_distinct_open_weights_for_the_same_instance(self):
        import math
        root = recheck.Q04.parent
        scope = {(row["pr"], row["instance"]): row for name in
                 (root.parent / "scope.csv", root / "scope_delta.csv") for row in read(name)}
        self.assertEqual(len(scope), 502)
        pending = [r for r in read(root / "queue.csv")
                   if r["group"] == "original open" and r["research_pair_passed"] == "False"]
        self.assertEqual(len(pending), 43)
        pairs = {(q["pr"], r["pr"], q["instance"]) for q in pending for r in scope.values()
                 if r["instance"] == q["instance"] and r["pr_status"] == "open"
                 and q["pr"] != r["pr"] and q["checkpoint_sha256"] != r["weights_sha256"]}
        table = read(root / "same_cell.csv")
        self.assertEqual(len(table), len(pairs))
        self.assertEqual(len(pairs), 12)
        self.assertEqual({(r["pr"], r["other_pr"], r["instance"]) for r in table}, pairs)
        for r in table:
            self.assertEqual(r["claim_ready"], "False")
            for prefix in ("", "other_"):
                pin = scope[r[prefix + "pr"], r["instance"]]
                self.assertEqual(r[prefix + "checkpoint_sha256"], pin["weights_sha256"])
                self.assertEqual(r[prefix + "head"], pin["head"])
                self.assertRegex(r[prefix + "metadata_blob"], "^[0-9a-f]{40}$")
                self.assertIn("/blob/" + pin["head"] + "/submissions/" + pin["instance"] + "/",
                              r[prefix + "metadata"])
            delta = float(r["reported_ha_e"]) - float(r["other_reported_ha_e"])
            scale = math.hypot(float(r["sigma_ha_e"]), float(r["other_sigma_ha_e"]))
            self.assertGreater(delta, 0)
            self.assertAlmostEqual(delta*1e6, float(r["original_minus_other_uha_e"]), places=7)
            self.assertAlmostEqual(scale*1e6, float(r["quadrature_uha_e"]), places=7)
            self.assertAlmostEqual(delta/scale, float(r["difference_over_quadrature"]), delta=5.1e-6)

    def test_optional_spin_batch_keeps_all_chains(self):
        import contextlib
        import io
        with patch.object(recheck, "inputs", return_value=[]), patch.object(recheck.subprocess, "call") as run:
            recheck.main(["344", "--spin-batch", "32", "--chunk-size", "64", "--dir", "no-run"])
            cmd = run.call_args.args[0]
            self.assertEqual(cmd[cmd.index("--spin-batch")+1], "32")
            self.assertEqual(cmd[cmd.index("--chunk-size")+1], "64")
            self.assertNotIn("--spin-chains", cmd)
            self.assertNotIn("--spin-burn", cmd)
            for args in (["344", "--spin-batch", "0"], ["39", "--spin-batch", "32"],
                         ["85", "--spin-batch", "32", "--replay-pair"]):
                with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
                    recheck.main(args + ["--dir", "no-run"])
            run.assert_called_once()

    def test_replays_keep_the_old_scorer_and_settings(self):
        import shlex
        import audit_queue
        sys.path.insert(0, str(recheck.ROOT))
        import verify
        rows = {int(r["pr"]): r for r in audit_queue.checklist()}
        for n in (39, 64, 85):
            cmd = shlex.split(rows[n]["replay_research_pair"])
            self.assertIn("--replay-pair", cmd)
            self.assertNotIn("--replay-pair", rows[n]["reproduce"])
            seeds, chunk, hours = recheck.replay_settings(recheck.checkpoint(n))
            self.assertEqual(list(map(int, cmd[cmd.index("--seeds")+1:][:2])), seeds)
            self.assertEqual(int(cmd[cmd.index("--chunk-size")+1]), chunk)
            self.assertEqual(float(cmd[cmd.index("--max-hours")+1]), hours)
        with patch.object(verify, "bundle_revision", return_value="a"*40), \
                patch.object(verify, "checkout", return_value=Path("/old")) as fetch:
            self.assertEqual(recheck.replay_runner(), [sys.executable, "/old/run_pair.py"])
            fetch.assert_called_once_with("jjoshua2/verifier", recheck.PAIR_REVISION)
        with patch.object(verify, "bundle_revision", return_value=recheck.PAIR_REVISION), \
                patch.object(verify, "checkout") as fetch:
            self.assertEqual(recheck.replay_runner()[1], str(verify.BUNDLE / "run_pair.py"))
            fetch.assert_not_called()

    def test_replay_rejects_changed_stream_and_inputs(self):
        import contextlib
        import io
        for extra in (["--seeds", "1", "2"], ["--chunk-size", "1"], ["--max-hours", "3"]):
            with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()), \
                    patch.object(recheck, "replay_runner", side_effect=AssertionError):
                recheck.main(["39", "--dir", "no-run", "--replay-pair", *extra])
        with self.assertRaises(ValueError):
            recheck.replay_settings(recheck.checkpoint(98))
        for key in ("weights_sha256", "state_sha256", "entry", "framework", "instance"):
            with self.assertRaises(ValueError):
                recheck.replay_settings(dict(recheck.checkpoint(39), **{key: "different"}))

    def test_proposal_and_submission_use_distinct_streams(self):
        import audit_queue as q
        from replay_lattice import reference
        self.assertEqual(set(reference(85, True)), {1612415308, 2096447360})
        self.assertEqual(set(reference(85)), {601, 602})
        with self.assertRaises(ValueError):
            reference(64, True)
        with self.assertRaises(ValueError):
            q.check_lattice(read(q.HERE / "lattice.csv"),
                            json.loads((q.HERE / "lattice.json").read_text()), proposal=True)

    def test_lattice_replay_needs_both_pinned_seeds_and_correct_lengths(self):
        import audit_queue as q
        table = read(q.HERE / "lattice.csv")
        evidence = json.loads((q.HERE / "lattice.json").read_text())
        key = "64-171217-1"
        self.assertEqual(q.check_lattice(table, evidence)["64", 1], 2)
        self.assertEqual(q.check_lattice(table, evidence)["64", 256], 0)
        r = next(t for t in table if t["seed"] == "171217" and t["sweeps"] == "1")
        self.assertEqual(q.check_lattice([r], {key: evidence[key]}), {})
        with self.assertRaises(ValueError):
            q.check_lattice([r, r], {key: evidence[key]})
        evidence[key]["requested_sweeps"] = 256
        with self.assertRaises(ValueError):
            q.check_lattice(table, evidence)
        evidence[key]["requested_sweeps"] = 1
        evidence[key]["energy_matches"] = False
        r["energy_matches"] = "False"
        with self.assertRaises(ValueError):
            q.check_lattice(table, evidence)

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
        self.assertIn("--chunk-size 4 --max-hours 8", rows_by_pr["39"]["reproduce"])
        self.assertNotIn("--seeds", rows_by_pr["39"]["reproduce"])
        self.assertIn("--seeds 98603901 98603902", rows_by_pr["39"]["replay_research_pair"])
        self.assertEqual(rows_by_pr["39"]["research_warnings"], "second/rhat")
        self.assertAlmostEqual(rows_by_pr["39"]["research_energy"], -0.024498108936231496, places=13)
        self.assertTrue(all(rows_by_pr[n]["research_pair_passed"] for n in ("39", "64", "85")))
        self.assertEqual(rows_by_pr["64"]["research_warnings"], "second/tails")
        self.assertAlmostEqual(rows_by_pr["85"]["research_energy"], -0.1995151630483128)
        self.assertIn("--chunk-size 4096", rows_by_pr["85"]["replay_research_pair"])
        self.assertEqual(rows_by_pr["40"]["research_sigma"], "")
        self.assertEqual(rows_by_pr["40"]["replay_research_pair"], "")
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
        pair = json.loads((q.HERE / "64-pair.json").read_text())
        # HEG physics gates often store only a boolean, unlike the statistical gates.
        gate = {"name": "kinetic_paths", "pass": True}
        pair["first.json"]["physics_gates"] = [gate]
        self.assertEqual(q.check_attempt(row, pair), "passed")
        gate["pass"] = False
        with self.assertRaises(ValueError):
            q.check_attempt(row, pair)
        gate["pass"] = True
        pair["summary.json"]["warnings"] = [[], []]
        with self.assertRaises(ValueError):
            q.check_attempt(row, pair)


@unittest.skipUnless(importlib.util.find_spec("numpy"), "requires numpy")
class Tuning(unittest.TestCase):
    def test_saved_profile_and_draw_integrity(self):
        import shutil
        import tempfile
        from spin_replay import saved_windows, summarize
        folder = recheck.Q04.parent
        pin = recheck.checkpoint(344)
        windows, replay = saved_windows(folder, pin)
        result = summarize(replay)
        self.assertEqual(result["paired_windows"][-1]["positive"], 11)
        self.assertAlmostEqual(result["min_without_one_chain"], .00924586277)
        self.assertEqual(windows[0][0].shape, (16, 64, 128))
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp)
            for filename in ("344-replay.json", "344-window-16.csv", "344-window-4096.csv"):
                shutil.copyfile(folder / filename, dest / filename)
            source = dest / "344-window-16.csv"
            lines = source.read_text().splitlines()
            altered = lines.copy()
            altered[1] = altered[1].rsplit(",", 1)[0] + ",0"
            source.write_text("\n".join(altered))
            with self.assertRaisesRegex(ValueError, "digest"):
                saved_windows(dest, pin)
            lines[1] = lines[2]
            source.write_text("\n".join(lines))
            with self.assertRaisesRegex(ValueError, "out-of-order"):
                saved_windows(dest, pin)

    def test_component_against_enumerated_hamiltonian(self):
        from itertools import combinations
        import numpy as np
        from spin_precision import component, inverse_det
        with self.assertRaises(ValueError):
            inverse_det(np.ones((2, 2), dtype=np.longdouble))
        rng = np.random.default_rng(9162)
        f = rng.normal(size=(6, 6))
        f = f + f.T
        K = np.triu(rng.normal(size=(6, 6)), 1)
        K = K + K.T
        states = list(combinations(range(6), 3))
        H = np.zeros((len(states), len(states)))
        phi = np.zeros(len(states))
        for k, up in enumerate(states):
            y = np.where(np.isin(np.arange(6), up), 1, -1)
            H[k, k] = (y @ K @ y) / 8
            down = np.flatnonzero(y < 0)
            phi[k] = (-1)**sum(up) * np.linalg.det(f[np.ix_(up, down)])
            for i in up:
                for j in down:
                    v = tuple(sorted(set(up) - {i} | {j}))
                    H[k, states.index(v)] = K[i, j]/2
        e = H @ phi / phi
        w = H @ H @ phi / phi - e**2
        for k, up in enumerate(states):
            y = np.where(np.isin(np.arange(6), up), 1, -1)
            r = np.sum(np.delete(H[k] * phi / phi[k], k)**2)
            for rev in (False, True):
                got = component(f.astype(np.longdouble), K.astype(np.longdouble), y, rev)
                np.testing.assert_allclose(got[:4], [phi[k], e[k], r, w[k]], rtol=1e-11, atol=1e-11)

    def test_profile_replay_ignores_only_zero_connections(self):
        from spin_replay import local_energy
        from types import SimpleNamespace
        import numpy as np
        connected = np.array([[[1], [2], [-1]], [[-1], [1], [0]]])
        weights = np.array([[2., -1., 0.], [0., 1., 1.]])
        h = SimpleNamespace(get_conn_padded=lambda samples: (connected, weights))
        system = SimpleNamespace(hamiltonian=h)
        x = np.array([[0], [1]])
        def evaluate(y):
            self.assertEqual(y[:, 0].tolist(), [0, 1, 1, 2, 1, 0])
            return np.log(1. + y[:, 0])
        np.testing.assert_allclose(local_energy(system, evaluate, x), [1., 1.5])
        with self.assertRaises(ValueError):
            local_energy(system, lambda y: np.full(len(y), np.nan), x)
        weights[0] = 0.
        with self.assertRaises(ValueError):
            local_energy(system, evaluate, x)

    def test_replay_retains_duplicates_and_bad_draws(self):
        from spin_replay import restore, compare
        import numpy as np
        order = np.zeros(2048, dtype=int)
        order[5*64] = 1
        actual = restore([0., 512.], order, (2, 16, 64))
        r = compare(actual, np.zeros_like(actual))
        self.assertEqual(r["short_minus_long"], 1/1024)
        self.assertEqual(r["paired_se"], 1/1024)
        self.assertEqual(r["n_outside_tolerance"], [1, 0])
        self.assertEqual(r["outside"][0]["chain"], 5)
        with self.assertRaises(ValueError):
            restore([0.], order, (2, 16, 64))
        with self.assertRaises(ValueError):
            compare(actual, actual * np.nan)

    def test_failed_endpoint_keeps_draw_and_fails(self):
        from spin_sensitivity import check_energies
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp)
            where = [(0, 63), (5, 0)]
            check_energies(dest, where, [1., 2.], [1., 2.], "test")
            self.assertFalse((dest / "failed-endpoints.json").exists())
            with self.assertRaises(AssertionError):
                check_energies(dest, where, [1., 2.], [1., 2.00001+1e-14j], "test")
            report = json.loads((dest / "failed-endpoints.json").read_text())
            self.assertFalse(report["passed"])
            self.assertEqual(report["outside"][0]["chain"], 5)
            self.assertEqual(report["outside"][0]["draw"], 0)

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
