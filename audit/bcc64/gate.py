"""Stop before fitting if the frozen parent fails the comparison used for this run."""

import json
import math
from pathlib import Path


def gate(r):
    c = r["combined"]
    mean, se = c["energy"]
    return (
        r["seed"] == 8064201
        and r["n"] == 12288
        and 0 <= r["start_z"] < 3
        and c["kinetic"]["pass"]
        and c["diagnostics"]["status"] in ("pass", "warn")
        and 0 < se < math.inf
        and abs(mean + 9441.763) < 3 * math.hypot(se, 0.122)
    )


if __name__ == "__main__":
    if not gate(json.loads(Path("parent.json").read_text())):
        raise SystemExit("Parent did not reproduce. Stop and inspect parent.json.")
