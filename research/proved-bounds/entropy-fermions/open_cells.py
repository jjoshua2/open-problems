"""Hubbard cells with open edges from the certificates of ../fermions: by step 6 of REPORT.md a floor for the torus with twice the open sides
(mirrored copies of the patch, same density) is a floor for the open cell.  Writes open.csv, which replay.py reads.

usage: python3 open_cells.py"""
import csv, os, re, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "fermions"))
import certify, proof, replay

HELD = ("Hubbard/square_64_O_28_8", "Hubbard/rectangular-6x16_96_O_42_8")               # trial cells: nothing is computed for them
use = {n: proof.Certificate(*certify.load(n)) for n in ("U8_n0875", "U8_n1", "U8_tm02_n0875", "box4_U8_n0875", "box4_U8_n1")}
rows = []
for r in csv.DictReader(open(os.path.join(HERE, "cells.csv"))):
    m = re.fullmatch(r"Hubbard/(square|rectangular-(\d+)x(\d+))_(\d+)_(O|PO)_(\d+)_([\d.]+)(?:_t12_(-?[\d.]+))?", r["instance"])
    if not m or r["instance"] in HELD: continue
    V, n = int(m[4]), int(m[6])
    a, b = (int(m[2]), int(m[3])) if m[2] else (round(V ** .5),) * 2
    assert a * b == V
    if m[5] == "O": a *= 2
    b *= 2
    got = replay.best((a, b, False), n * a * b // V, float(m[7]), float(m[8] or 0), use)
    rows.append(dict(instance=r["instance"], torus=f"{a}x{b}", floor=replay.down(got[0]) if got else "", certificates=got[1] if got else ""))
    print(*rows[-1].values(), flush=True)
with open(os.path.join(HERE, "open.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, ["instance", "torus", "floor", "certificates"]); w.writeheader(); w.writerows(rows)
