"""Proves the stored certificates again and compares with floors.csv.

    python3 replay.py            all
    python3 replay.py L8_        those whose name starts like this
"""
import csv
import json
import os
import sys
import numpy as np
from certify import HERE, replay

with open(os.path.join(HERE, "floors.csv")) as f:
    listed = {r["certificate"]: float(r["floor"]) for r in csv.DictReader(f)}
chosen = [name for name in listed if name.startswith(sys.argv[1] if len(sys.argv) > 1 else "")]
if not chosen:
    sys.exit("no certificate has such a name")
bad = 0
for name in chosen:
    path = os.path.join(HERE, "certificates", name + ".npz")
    meta = json.loads(str(np.load(path, allow_pickle=False)["meta"]))
    if name != f"L{meta['L']}_U{meta['U']:g}":          # the file must belong to the cell that it is listed for
        bad += 1
        print("WRONG CELL", name, meta["L"], meta["U"])
    elif not replay(path) >= listed[name]:              # also fails when the value is not a number
        bad += 1
        print("BELOW THE LISTED FLOOR", listed[name])
sys.exit(f"{bad} floors failed" if bad else 0)
