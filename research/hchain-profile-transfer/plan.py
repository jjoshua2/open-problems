"""Target-independent schedules. Only the published one-bohr A200 column is read."""

import csv
import math
from pathlib import Path

here = Path(__file__).resolve().parent


def requests(n, donor):
    cuts = range(1, n)
    boundary = [
        math.comb(2 * r + 1, r) if r <= 4 else 1000
        for r in (min(i, n - i) for i in cuts)
    ]
    flat = [min(200, b) for b in boundary]
    limit = 97 * sum(k * k for k in flat) // 100

    def scale(weights):
        def rounded(m):
            return [
                b if b <= 10 else min(b, max(1, math.floor(m * x / 1000)))
                for x, b in zip(weights, boundary, strict=True)
            ]

        lo, hi = 0, 1000000
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if sum(x * x for x in rounded(mid)) <= limit:
                lo = mid
            else:
                hi = mid
        if not lo or sum(x * x for x in rounded(lo + 1)) <= limit:
            raise ValueError("bad scale")
        return lo, rounded(lo)

    def linear(i):
        j, r = divmod(102 * i, n)
        return donor[j - 1] if r == 0 else ((n - r) * donor[j - 1] + r * donor[j]) / n

    ma, a = scale([linear(i) for i in cuts])
    ms, s = scale([math.sqrt(math.sin(math.pi * min(i, n - i) / n)) for i in cuts])
    return ma, ms, limit, list(zip(cuts, flat, [200] * (n - 1), a, s, strict=True))


def main():
    with (here.parent / "hchain-320/b200/caps.csv").open() as f:
        donor = [int(r["A200"]) for r in csv.DictReader(f)]
    if len(donor) != 101 or max(donor) != 235:
        raise ValueError("expected A200")
    for n in [70, 102]:
        ma, ms, limit, rows = requests(n, donor)
        print(
            n,
            ma,
            ms,
            limit,
            [(max(cs), sum(x * x for x in cs)) for cs in list(zip(*rows))[1:]],
        )
        with (here / str(n) / "caps.csv").open("w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["cut", "reference", "F", "A", "S"])
            w.writerows(rows)


if __name__ == "__main__":
    main()
