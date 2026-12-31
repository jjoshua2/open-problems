"""Writes the tables between the two marks of REPORT.md from certificates/floors.json and floors.csv."""
import csv
import glob
import json
import math
import os
from fractions import Fraction as Fr
import check

HERE = os.path.dirname(os.path.abspath(__file__))
A, B = "<!-- results -->", "<!-- end of results -->"

if __name__ == "__main__":
    store = json.load(open(os.path.join(HERE, "certificates", "floors.json")))
    out = ["## Certificates", "", "E0/V >= value + mu n for all densities, proved by `check.py`.", "",
           "| Certificate | Model | Sites of C | T | Steps for L | value | mu | Floor at n0 | n0 | Sides at least |", "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for name, value in store.items():
        c = check.load(os.path.join(HERE, "certificates", name + ".npz"))
        kind, *par = c["model"]
        big = len(c["cluster"]) > (8 if kind == "tj" else 6)
        n0 = Fr(c["n0"]).limit_denominator(100)
        text = {"tj": "t-J, J = {}", "chain": "Hubbard chain, U = {}", "hubbard": "Hubbard U = {}, t2 = {}"}[kind].format(*par)
        sides = "open chain" if kind == "chain" else "7" if name == "tj04" else "5"
        out.append(f"| {name} | {text} | {len(c['cluster'])} | {c['T']:.4g} | {c.get('steps_L', 14 if big else 25)} | {value:.7f} | {c['mu']} | {math.floor((value + c['mu'] * float(n0)) * 1e6 + 1e-3) / 1e6:.6f} | {n0} | {sides} |")
    rows = list(csv.DictReader(open(os.path.join(HERE, "floors.csv"))))
    better = [r for r in rows if r["better"] == "yes"]
    held = sum(bool(r["note"]) for r in better)
    first = sum(not r["registered"] and not r["sums_of_squares"] and not r["note"] for r in better)
    out += ["", "## Cells", "", f"{len(better)} cells get a better floor than the registry of 24 December (23:51 UTC) and `../fermions` have, {held} of them trial cells that are held back; {first} of the others had no floor at all."
            " `floors.csv` lists all cells. The registry has moved since; `CERTIFIED_LOWER_BOUNDS.md` on the branch `research-index` is what counts.", "",
            "| Cell | Best energy | Registered | Sums of squares | New floor | Gap | From |", "|---|---:|---:|---:|---:|---:|---|"]
    cut = lambda x: x[:9]
    for r in better:
        out.append(f"| {r['instance']}{' (' + r['note'].replace(':', ',') + ')' if r['note'] else ''} | {cut(r['best_energy'])} | {cut(r['registered'])} | {cut(r['sums_of_squares'])} | {r['floor']} | {r['gap']} | {r['certificates']} |")
    path = os.path.join(HERE, "REPORT.md")
    text = open(path, encoding="utf-8").read()
    head, tail = text[:text.index(A)], text[text.index(B):]
    open(path, "w", encoding="utf-8").write(head + A + "\n" + "\n".join(out) + "\n" + tail)
    print(len(better), "better,", held, "held back,", first, "first floors")
