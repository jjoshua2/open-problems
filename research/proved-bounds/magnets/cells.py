"""Sets the periodic cells each certificate claims, and drops those the cluster does not fit.  usage: python3 cells.py"""
import glob, json
import proof
from optimize import Problem

WANT = {"kagome": [6, 8, 10, 12, 14, 16, 18, 20, 24, 28], "shuriken": [4, 6, 8], "shastry": [4, 5, 6, 7, 8, 9],
        "square": [8, 10, 12, 14, 16, 18, 20]}

for path in sorted(glob.glob("certificates/*.json")):
    c = json.load(open(path))
    P = Problem(proof.COUPLINGS[c["lattice"]](c["coupling"]), [tuple(p) for p in c["cluster"]], triple=False)
    two = proof.exact_weights(P, dict(c, commutators=[]))[0]
    c["cells"], sizes = [], []
    for cell in [[100, 1]] if c["lattice"] == "chain" else [[L, L] for L in WANT[c["lattice"]]]:
        try: sizes.append(proof.torus_check(P, two, cell)); c["cells"].append(cell)
        except AssertionError as e: print(path, cell, "left out:", e)
    json.dump(c, open(path, "w"), indent=0)
    print(path, c["bound"], sizes, flush=True)
