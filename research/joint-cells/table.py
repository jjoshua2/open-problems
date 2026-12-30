"""Jointly trained against carried from one cell, on cells kept out of the training: energies, and the difference before and after the same refit."""

import json
import os

import numpy as np

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
SETS = (("2D, first training", "joint", "one26"), ("2D, second training", "joint8", "joint", "one26r"), ("3D, sixth training", "joint3v", "near54"), ("3D, sixth training, carried from rs 15", "joint3v", "far54"), ("3D, fifth training, from 54 electrons", "joint3u", "one54"), ("3D, fifth training, from 14 electrons", "joint3u", "one14"))


def load(name):
    return json.load(open(name)) if os.path.exists(name) else {}


def show(p):
    return "%.1f ± %.1f" % (p["E"], p["se"])


for title, a, b, *other in SETS:
    c2 = other[0] if other else b  # the arm of the refits, if it is not b
    A, B = (load(f"{D}/held_{k}.json") for k in (a, b))
    print(f"\n{title}\n\n| Cell | {a} | {b} | Difference | {a}, refitted | {c2}, refitted | Difference |\n|---|---:|---:|---:|---:|---:|---:|")
    for c in sorted(A, key=lambda c: tuple(map(float, c.split("@")))):
        row = []
        for p, q in ((A, B), [load(f"{D}/refit_{k}_{c}.json") for k in (a, c2)]):
            p, q = p.get(c), q.get(c)
            row += [show(p) if p else "", show(q) if q else "", "%.0f ± %.0f" % (p["E"] - q["E"], np.hypot(p["se"], q["se"])) if p and q else ""]
        print("| " + " | ".join(["%s electrons, rs %s" % tuple(c.split("@"))] + row) + " |")
