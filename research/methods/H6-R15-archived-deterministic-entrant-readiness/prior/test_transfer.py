"""Fast identities, exact ten-row regression and optional source validation."""
import csv
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path
import sys
from unittest import TestCase, main

from exchange import exchange, overlaps
from prove import rows
from transfer import charge, interaction, m, t, W, P, Q

ROOT = Path(__file__).resolve().parent


def check_sources(path):
    records = json.loads(path.read_text())["sources"]
    found = set()
    for source in records:
        raw = source["raw"].encode()
        obj = json.loads(raw)
        n, params = obj["n_sites"], obj["params"]
        r = params["R"]
        if n not in (2, 4, 6, 8, 10) or r not in (10, 15):
            continue
        blob = b"blob %d\0" % len(raw) + raw
        assert hashlib.sha1(blob).hexdigest() == source["sha"] == source["live"]
        assert obj["instance_id"] == source["id"] == f"Hchain/chain_{n}_O_R{r}_none"
        assert (obj["model"], obj["boundary"], obj["lattice"]) == ("Hchain", "O", "chain")
        assert params == {"N_up": n//2, "N_dn": n//2, "R": r, "basis": "none"}
        found.add((r, n))
    assert len(found) == 10


class Check(TestCase):
    def test_atoms(self):
        self.assertEqual(m[1:4], [F(87, 32)]*3)
        self.assertEqual(t[1:4], [F(19, 16)]*3)
        for i in range(7):
            for j in range(7):
                self.assertEqual(charge(i, j), charge(j, i))

    def test_neutral_1s(self):
        # Exact classical Coulomb interaction of two neutral hydrogen atoms.
        self.assertEqual(interaction(0, 0, 0, 0),
                         ({}, {-1: 1, 0: F(5, 8), 1: F(-3, 4), 2: F(-1, 6)}))

    def test_asymptotes(self):
        for a, b, d, l in zip(P, Q, (1, 1, -2), (-1, -1, 3)):
            self.assertEqual(interaction(0, a, 0, a)[0], {-3: d*F(13, 8)**2})
            self.assertEqual(interaction(0, a, 0, b)[0], {-4: l*F(117, 16)})
            left = W(0, a, 0, b, 10)
            self.assertEqual(left, tuple(-v for v in W(0, b, 0, a, 10)))

    def test_exchange(self):
        for r in (10, 15):
            self.assertEqual(exchange(r, 2)[:2], (0, 0))
            for i in (2, 4, 6, 8):
                mass, potential = overlaps(r, i*r)
                self.assertTrue(0 < mass < F(7, 10**6))
                self.assertLess(potential, 3*mass)

    def test_replay(self):
        with (ROOT/"bounds.csv").open() as file:
            result = list(csv.reader(file))[1:]
        self.assertEqual(list(rows()), [tuple(map(int, row)) for row in result])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    if len(sys.argv) == 2:
        check_sources(Path(sys.argv.pop()))
    main()
