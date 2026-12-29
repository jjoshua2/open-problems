"""Recalculate the 114-electron displacement checks and time projections from the archived runs."""
import json
from pathlib import Path
from statistics import mean, median

from budget import project


def read(name):
    return json.loads((Path(__file__).with_name("timings")/(name+".json")).read_text())


def describe(name):
    r = read(name)
    parts = [r["moved"+str(i)] for i in range(3)]
    changes = sum([k["delta_kinetic"] for k in parts], [])
    fixture = r["second_vs_archived"]["kinetic"]
    assert len(fixture) == 20 and len(changes) == 48
    print(name, "kinetic max (ordinary, crowded, moved), mean moved",
          *(max(map(abs, values)) for values in (fixture[:16], fixture[16:], changes)), mean(changes))
    for i, (mode, method) in enumerate((("all", "first_s"), ("one", "second_s"))):
        step = median(r[mode]["seconds"])
        energy = median(k[method] for k in parts)
        _, hours, limit = project(114, i == 1, step, energy, 1, 4)
        print(mode, "acceptance, seconds per transition, seconds per energy, hours, seconds left per energy",
              *(round(x, 6) for x in (mean(r[mode]["acceptance"]), step, energy, hours, limit)))
    return [k["x_sha256"] for k in parts]


if __name__ == "__main__":
    for a, b in [("initial", "compensated"), ("short", "short-compensated")]:
        left, right = describe(a), describe(b)
        if left != right:
            raise ValueError("the two backends measured different positions")
