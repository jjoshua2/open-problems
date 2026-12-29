"""Use the geometric profile at the existing P320 squared-rank budget."""

import csv
import json
import math
import sys

from plan import here
from sweep import limits, sweep


def schedule():
    with (here.parent / "hchain-320/b320/P320.json").open() as f:
        original = json.load(f)
    limit = 97 * original["sum_squares"] // 100
    n = 102

    def caps(k):
        result = []
        for i, r in enumerate(original["ranks"], 1):
            j = min(i, n - i)
            raw = math.floor(k * math.sqrt(math.sin(math.pi * j / n)) / 1000)
            result.append(r if j <= 2 else min(raw, math.comb(2 * j + 1, j)))
        return result

    low, high = 300000, 500000
    while low + 1 < high:
        mid = (low + high) // 2
        if sum(x * x for x in caps(mid)) <= limit:
            low = mid
        else:
            high = mid
    new = caps(low)
    if not sum(x * x for x in new) <= limit < sum(x * x for x in caps(low + 1)):
        raise ValueError("bad scale")
    print("S320", low / 1000, max(new), sum(x * x for x in new), limit)
    with (here / "one/caps.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["cut", "S320"])
        w.writerows(enumerate(new, 1))


def grow():
    from continue_run import filtered
    from train import b, d, from_tag

    bounds = limits(here / "one/caps.csv", "S320", 102)
    op = filtered()
    sweep(b, d, op, from_tag("P320", dot=2), bounds, False, "S320")


if __name__ == "__main__":
    if sys.argv[1] == "grow":
        grow()
    elif sys.argv[1] == "plan":
        schedule()
    else:
        raise ValueError(sys.argv[1])
