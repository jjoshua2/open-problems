"""Floors of the tj04 cells if its L is made in 30 steps instead of 14: check.py then proves -2.2276086 (logs/more_steps.log); same slack and rounding as table.py.  Writes tj04_30_steps.csv."""
import csv
import table as t
rows = [r for r in csv.DictReader(open("verdict.csv")) if r["certificates"] == "tj04"]; t.C["tj04"]["v"] = -2.2276086
w = csv.writer(open("tj04_30_steps.csv", "w", newline="")); w.writerow(["instance", "floor_to_register_now", "floor_with_30_steps", "registered_now", "best_energy"])
for r in rows + [dict(instance="tJ/square_16_O_h2_J0.4", floor_to_register="-0.678049", registered_now="", best_energy="-0.56436")]:
    v, how = t.floor(r["instance"], t.SLACK); assert how == "tj04" and v < float(r["best_energy"]); w.writerow([r["instance"], r["floor_to_register"], t.down(v), r["registered_now"], r["best_energy"]]); print(r["instance"], r["floor_to_register"], t.down(v))
