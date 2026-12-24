"""Jointly trained against carried from one cell, on cells kept out of the training: energies, and the difference before and after the same refit."""

import glob
import json
import os

import numpy as np

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
SETS = {2: ("joint", "one26"), 3: ("joint3d", "one14")}

for dim, (a, b) in SETS.items():
    if not os.path.exists(f"{D}/held_{a}.json"):
        continue
    A, B = (json.load(open(f"{D}/held_{k}.json")) for k in (a, b))
    print(f"\n{dim}D\n\n| Cell | Jointly trained | From one cell | Difference | Joint, refitted | One cell, refitted | Difference |\n|---|---:|---:|---:|---:|---:|---:|")
    for c in sorted(A, key=lambda c: tuple(map(float, c.split("@")))):
        row = []
        R = [json.load(open(f)) if os.path.exists(f) else {} for f in (f"{D}/refit_{k}_{c}.json" for k in (a, b))]
        for p, q in ((A, B), R):
            if c in p and c in q:
                p, q = p[c], q[c]
                row += ["%.1f ± %.1f" % (p["E"], p["se"]), "%.1f ± %.1f" % (q["E"], q["se"]), "%.0f ± %.0f" % (p["E"] - q["E"], np.hypot(p["se"], q["se"]))]
            else:
                row += ["", "", ""]
        print("| " + " | ".join(["%s electrons, rs %s" % tuple(c.split("@"))] + row) + " |")
