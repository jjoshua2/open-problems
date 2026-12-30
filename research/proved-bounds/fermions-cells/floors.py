"""Proves what certificates give on the cells of all shapes in cells.csv and writes floors/NAME.json: floor at density n = value + mu (n - density) - lost[shape].

    python3 floors.py NAME ...            certificates/NAME.npz
    python3 floors.py --old               all certificates of ../fermions-wide and ../fermions

A certificate of one cell holds for this cell and number of electrons only."""
import csv
import json
import os
import sys
import relax
import cellproof
import proof
from shapes import parse

HERE = os.path.dirname(os.path.abspath(__file__))


def shapes():
    out = set()
    for r in csv.DictReader(open(os.path.join(HERE, "cells.csv"))):
        got = parse(r["instance"])
        if got:
            out.add(got[0])
    return sorted(out)


def write(name, C):
    q = C.q
    out = dict(U=q["U"], tp=q["tp"], density=q["density"], value=C.value, mu=float(C.lam[0]))
    if q.get("side"):
        a, b = q["side"] if isinstance(q["side"], list) else [q["side"]] * 2
        lost = sum(c * max(C.lift(i, tuple(k)) for k in x.k) for i, (x, c) in enumerate(zip(C.P.blocks, C.cost)))
        out.update(cell=[a, b], lost={f"{a}x{b}": 1.001 * lost})
    else:
        out["box"] = max(max(b.boxes) for b in C.P.blocks)
        out["lost"] = {f"{c[0]}x{c[1]}{'A' if c[2] else ''}": 1.001 * C.floor(c, q["density"])[1] for c in shapes() if min(c[:2]) >= out["box"]}
    json.dump(out, open(os.path.join(HERE, "floors", name + ".json"), "w"), indent=0)
    print(name, out["U"], out["tp"], out["density"], f"{out['value']:.7f}", f"mu {out['mu']:.4f}", "lost", {k: float(f"{v:.1e}") for k, v in out["lost"].items()}, flush=True)


if __name__ == "__main__":
    if sys.argv[1:] == ["--old"]:
        import replay
        for name, C in replay.collection().items():
            write(name.replace("/", "_"), C)
    else:
        for name in sys.argv[1:]:
            write(name, proof.Certificate(*cellproof.load(os.path.join(HERE, "certificates", name + ".npz"))))
