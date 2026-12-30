"""Analytic fixtures and independent checks on the three compact banks."""

import contextlib
import json
import unittest
from pathlib import Path
import numpy as np
from chunks import unpack
from controls import plan, two_arm
from frozen import digest, terms, base
from report_mixed import histories, matched
from report_warm import compare_hits
from stress_warm import risks, indices, sha

root = Path(__file__).resolve().parent


def read(path):
    return json.loads(Path(path).read_text())


class Analytic(unittest.TestCase):
    def test_signed_cross(self):
        # Sampling weights exactly match p squared, with negative relative signs.
        p = np.array([1.0, -2.0, 3.0, 2.0])
        q = np.array([-1.0, 3.0, 2.0, -4.0])
        h = np.random.default_rng(2).normal(size=(4, 4))
        h = h + h.T
        idx = np.repeat(np.arange(4), (p * p).astype(int))

        def rows(x):
            a = (h @ x) / x
            return np.stack((a, np.log(abs(x)), a, a), axis=1)[idx, None, :]

        a, b = rows(p), rows(q)
        sig = np.sign(q * p)[idx, None]
        target = (q @ h @ q) / (q @ q) - (p @ h @ p) / (p @ p)
        for scale in [0.4, 3.0]:
            mu, inf, z = terms(a, b, sig, 1, scale)
            self.assertAlmostEqual(mu, target)
            self.assertAlmostEqual(inf.mean(), 0.0)
            self.assertAlmostEqual(z["hermitian"].mean(), 0.0)
            self.assertGreater(
                abs(terms(a, b, abs(sig), 1, scale)[2]["hermitian"].mean()), 0.01
            )
            self.assertAlmostEqual(terms(a, b, sig, -1, scale)[0], -target)
            a[:, :, 0] += 50
            b[:, :, 0] += 50
        with self.assertRaises(ValueError):
            terms(a, b, sig * 0, 1, 1)

    def test_kinetic(self):
        # Smooth periodic pair, integrated against p squared on a full period.
        x = np.arange(2048) * np.pi / 1024

        def rows(n):
            v = 2 + np.cos(n * x)
            lap = 0.5 * n * n * np.cos(n * x) / v
            grad = 0.5 * (n * np.sin(n * x) / v) ** 2
            return np.stack([lap, np.log(v), lap, grad], 1)[:, None, :]

        p, q = rows(1), rows(3)
        z = terms(p, q, np.ones(p.shape[:2]), -1, 1.4)[2]
        for a in z.values():
            self.assertAlmostEqual(
                float(np.mean(np.exp(2 * p[:, :, 1]) * a)), 0.0, places=12
            )

    def test_start_unit(self):
        a = np.zeros((32, 24), bool)
        a[:8, 0] = True
        b = a.copy()
        d = compare_hits(a, b)
        self.assertAlmostEqual(d["short"]["early_minus_late"]["se"], 1 / 24)
        self.assertEqual(d["change_in_excess"]["se"], 0.0)
        j = {"m": dict(jack=[1.0, 2.0, 3.0], value=2.0)}
        self.assertEqual(two_arm(j, j)["m"]["difference_se"], 0.0)
        self.assertGreater(two_arm(j, j)["m"]["shared_se"], 1.0)

    def test_paired_binomial(self):
        one = np.ones(11, bool)
        v = matched(one, one)
        self.assertEqual(v["exact_p"], 1.0)
        self.assertEqual(v["both"], 11)
        self.assertAlmostEqual(matched(one, ~one)["exact_p"], 2.0**-10)


class Evidence(unittest.TestCase):
    def compare(self, p, q, s, cal, stored, direct, ab):
        # Independently implement each normalization and correction using chain totals.
        w = np.exp(2 * (q[:, :, 1] - p[:, :, 1]))
        rho = s * np.sqrt(w) / cal["scale"]
        a, b = p[:, :, 0], q[:, :, 0]
        t = p[:, :, 2] - p[:, :, 3]
        h = rho * (b - a)
        k = rho**2 * (q[:, :, 2] - q[:, :, 3]) - t
        m = np.stack((a, w * b, w, h, k, t)).mean(1)
        n = m.shape[1]

        def test(x, y):
            r = np.c_[m.mean(1), (m.sum(1, keepdims=True) - m) / (n - 1)]
            mu, v, total, c, d, g = r
            v = cal["orientation"] * (v / total - mu) if x else mu
            shifts = dict(raw=0.0, kinetic=d if x else g, hermitian=c)
            fit = cal if x else ab
            for tag, entry in y.items():
                vals = v - shifts[tag] * fit["coefficients"].get(tag, 0)
                np.testing.assert_allclose(
                    vals, np.r_[entry["value"], entry["jack"]], atol=2e-9, rtol=0
                )
                self.assertAlmostEqual(
                    entry["se"], vals[1:].std() * np.sqrt(n - 1), places=8
                )

        test(True, stored)
        test(False, direct)

    def test_bcc(self):
        with contextlib.chdir(root / "bcc"):
            d = unpack(Path("."))
            self.assertEqual(
                str(d["sha"]), digest(base.parent / "gas-refit/bcc/joint.npz")
            )
            self.assertEqual(
                str(d["binary"]), str(np.load(base / "bcc/pilot.npz")["binary"])
            )
            self.compare(
                *d["rows"].transpose(1, 0, 2, 3),
                d["signs"],
                plan("bcc"),
                read("long.json")["controls"]["all"],
                read("absolute.json")["all"],
                read("direct-plan.json"),
            )

    def test_fcc(self):
        with contextlib.chdir(root / "fcc"):
            data = np.load("paired.npz")
            self.assertEqual(str(data["sha"]), digest(base / "fcc/robust.npz"))
            for label, r in zip(
                ["short", "long"], data["rows"].transpose(1, 0, 2, 3, 4)
            ):
                self.compare(
                    *r[:, :, :, [0, 1, 3, 4]],
                    r[0, :, :, 2] * r[1, :, :, 2],
                    plan("fcc"),
                    read("warm.json")[label]["controls"],
                    read("absolute.json")[label],
                    read("direct-plan.json"),
                )

    def test_history(self):
        with contextlib.chdir(root / "fcc"):
            h = histories()
            z = [x for b in h for x in b["cases"]]
            self.assertEqual(len(z), 4)
            self.assertTrue(all(x["fixed_through_210"] for x in z))
            v = np.load("mixed.npz")
            np.testing.assert_array_equal(v["logs"][0, 0], v["logs"][1, 0])
            np.testing.assert_allclose(
                v["logs"][:, -1], v["rows"][:, :, 1], atol=1e-7, rtol=0
            )
            self.assertEqual(
                matched(*(v["logs"][:, 20] < -200)), read("mixed.json")["after200"]
            )

    def test_acceptance_terms(self):
        with contextlib.chdir(root / "fcc"):
            v = np.load("proposal-terms.npz")["terms"]
            self.assertEqual(v.shape, (4, 220, 3))
            for record, table in zip(read("rejections.json")["cases"], v, strict=True):
                a, b, u = table.T
                self.assertEqual(int((a[:210] > 0).sum()), record["positive_target"])
                self.assertTrue((a[:210] + b[:210] < u[:210]).all())
                self.assertTrue((b[210:] == 0).all())
                self.assertEqual(
                    (np.flatnonzero(a + b > u) + 1).tolist(), record["accepted_plain"]
                )
                logs = np.load(f"history-{record['seed']}.npz")["logs"][
                    :, record["chain"]
                ]
                self.assertAlmostEqual(
                    logs[0] + a[a + b > u].sum() / 2, logs[-1], places=7
                )

    def test_production(self):
        with contextlib.chdir(root / "fcc"):
            d = np.load("production.npz")
            rows = d["rows"]
            y = read("production.json")
            self.compare(
                *rows[:, :, :, [0, 1, 3, 4]],
                rows[0, :, :, 2] * rows[1, :, :, 2],
                plan("fcc"),
                y["report"]["controls"],
                y["direct"],
                read("direct-plan.json"),
            )
            self.assertEqual(y["low"], (d["warm"][[20, 22]] < -200).sum(1).tolist())
            np.testing.assert_allclose(
                rows[:, :, :, [1, 2]], d["fields"][:, 1::2], rtol=0, atol=1e-7
            )

    def test_stress(self):
        for family in ["bcc", "fcc", "mixed", "production"]:
            with contextlib.chdir(root / ("bcc" if family == "bcc" else "fcc")):
                tag = "-" + family if family in ("production", "mixed") else ""
                d = (
                    unpack(Path("."))
                    if family == "bcc"
                    else np.load(family + ".npz" if tag else "paired.npz")
                )
                saved = np.load("extreme" + tag + ".npz")
                stress = read("stress" + tag + ".json")
                ids = indices(risks(family, d))
                for name, x in ids.items():
                    np.testing.assert_array_equal(x, saved[name])
                np.testing.assert_array_equal(
                    saved["index"], np.unique(list(ids.values()))
                )
                self.assertEqual(stress["positions_sha256"], sha(saved["x"]))
                err = np.abs(list(stress["errors"].values()))
                self.assertEqual(
                    err.shape, (1 if family == "mixed" else 2, len(saved["x"]), 6)
                )
                self.assertTrue((err < [1e-6, 1e-6, 1e-4, 1e-4, 1e-4, 1e-4]).all())


if __name__ == "__main__":
    unittest.main()
