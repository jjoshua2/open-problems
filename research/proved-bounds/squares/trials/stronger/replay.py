"""Proves the stored certificates again and compares with floors.csv.

    python3 replay.py            all
    python3 replay.py square10_  those whose name starts like this
"""
import csv
import os
import re
import sys
from certify import HERE, replay

with open(os.path.join(HERE, "floors.csv")) as f:
    listed = {r["certificate"]: float(r["floor"]) for r in csv.DictReader(f)}
bad = 0
for name, value in listed.items():
    if not name.startswith(sys.argv[1] if len(sys.argv) > 1 else ""):
        continue
    kind, L, p, q = re.fullmatch(r"([a-z]+)(\d+)_(\d+)-(\d+)", name).groups()
    if replay(kind, int(L), f"{p}/{q}") < value:
        bad += 1
        print("BELOW THE LISTED FLOOR", value)
sys.exit(f"{bad} floors failed" if bad else 0)
