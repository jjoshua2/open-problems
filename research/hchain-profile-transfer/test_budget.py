"""Cheap tests on arbitrary chain lengths, hard caps, and the frozen schedules."""

import csv
import json
from math import comb, pi, sin, sqrt
from pathlib import Path

from sine_budget import allocate, boundary, flat_budget

here = Path(__file__).resolve().parent


def test_cases():
    for n in [7, 10, 32, 70, 102, 144, 258, 512]:
        for rank in [16, 64, 100, 200, 320, 750]:
            for pct in [70, 97, 100]:
                b = flat_budget(n, rank, pct)
                for peak in (rank, None):
                    m, r = allocate(n, b, peak=peak)
                    assert len(r) == n - 1 and min(r) > 0 and r == r[::-1]
                    assert sum(x * x for x in r) <= b
                    caps = [
                        min(peak or b, comb(2 * j + 1, j))
                        for j in (min(i, n - i) for i in range(1, n))
                    ]
                    assert all(x <= y for x, y in zip(r, caps, strict=True))
                    assert all(
                        x == boundary(i + 1, peak or 10) for i, x in enumerate(r[:2])
                    )
                    if m is None:
                        assert r == caps
                        continue
                    up = r.copy()
                    for i in range(2, n - 3):
                        j = min(i + 1, n - i - 1)
                        weight = sqrt(sin(pi * j / n))
                        assert r[i] == min(caps[i], max(1, int(m * weight / 1000)))
                        up[i] = min(caps[i], max(1, int((m + 1) * weight / 1000)))
                    assert sum(x * x for x in up) > b
    for args in [(1, 10), (70, 1), (102, 102), (20, 150, 0)]:
        try:
            allocate(*args)
        except ValueError:
            continue
        raise AssertionError(args)


def test_frozen():
    for n in (70, 102):
        _, r = allocate(n, flat_budget(n, 200))
        with (here / str(n) / "caps.csv").open() as f:
            assert r == [int(x["S"]) for x in csv.DictReader(f)]
    p = json.loads((here.parent / "hchain-320/b320/P320.json").read_text())
    _, r = allocate(102, 97 * p["sum_squares"] // 100, edges=p["ranks"])
    with (here / "one/caps.csv").open() as f:
        assert r == [int(x["S320"]) for x in csv.DictReader(f)]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    test_cases()
    test_frozen()
    print("288 budgets and 3 frozen requests passed")
