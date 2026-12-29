"""Conditional fcc 184 wall budgets in hours. No inputs from any scored pair."""
from pathlib import Path
from statistics import median
import json
import math

HERE = Path(__file__).resolve().parent


def load(name):
    return json.loads((HERE/(name+"61.json")).read_text())


def estimate(variant, adaptive, check):
    rows = load("draft")["times"]
    result = {}
    for mode, step in [("all", 1.2887918938958371), ("one", 20.29101277418352)]:
        def sample(key, count):
            vals = [t[key] for t in rows if t["mode"] == mode and t["variant"] == variant and t["count"] == count]
            assert len(vals) == 3 and all(v > 0 and math.isfinite(v) for v in vals)
            return median(vals)

        factor = 184 if mode == "one" else 1
        minimum = 20*184*factor
        spacing = 80*(4*math.pi/3)**(1/3)
        paths = math.ceil(4*factor*(spacing/step)**2/3)
        burn = 50*math.ceil(max(minimum, min(10*minimum, paths))/50)
        start = sample("move_s", 50)
        if adaptive:
            assert variant == 1
            start = load("adaptive")[mode]["seconds_per_move"]
        move, energy = sample("move_s", 184), sample("energy_s", 184)
        core = (burn*start+512*184*move+65536*energy)/3600
        end = load(check)["projected_h_per_sampler"]
        result[mode] = dict(burn=burn, warm_ms=1000*start, move_ms=1000*move, energy_ms=1000*energy,
                            sampling_h=core, closing_h=end, subtotal_h=core+end)
    result["sequential_subtotal_h"] = sum(a["subtotal_h"] for a in result.values())
    fixed = sum(result[name]["closing_h"]+65536*result[name]["energy_ms"]/3.6e6
                for name in ("all", "one"))
    # Optimistic bound with today's energy and packaged replay costs held fixed.
    result["fixed_h"] = fixed
    for reserve in [0., .5]:
        free = 4-fixed-reserve
        result[f"move_speedup_needed_with_{reserve:g}h_reserved"] = (
            (result["sequential_subtotal_h"]-fixed)/free if free > 0 else None)
    return result


if __name__ == "__main__":
    for label, variant, adaptive, check in [("draft", 0, False, "closing"),
                                             ("candidate", 1, False, "closing"),
                                             ("with workers", 1, False, "workers"),
                                             ("uniform start sensitivity", 1, True, "workers")]:
        print(label, json.dumps(estimate(variant, adaptive, check), indent=2, allow_nan=False))
