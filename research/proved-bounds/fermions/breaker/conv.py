"""Reads the benchmark's own instance files and checks t1, t2, U, Nf, boundary, size for every row of floors.csv."""
import csv, json, os, sys
sys.path.insert(0, "/tmp/brk_c")
from momenta import parse
root = "/tmp/brk_c/pub/qmbl/data/"
miss = 0; n = 0
keys = {}
for r in csv.DictReader(open("/tmp/brk_c/floors.csv")):
    f = root + r["instance"] + ".json"
    L, bc, Nf, U, tp = parse(r["instance"])
    if not os.path.exists(f):
        miss += 1; print("no file", r["instance"]); continue
    d = json.load(open(f)); p = d["params"]
    keys.setdefault(tuple(sorted(p)), []).append(r["instance"])
    ok = d["n_sites"] == L[0]*L[1] and d["boundary"] == bc and p.get("Nf") == Nf and float(p["U"]) == U and float(p.get("t2", 0)) == tp and float(p.get("t1", 1)) == 1
    n += 1
    if not ok: print("MISMATCH", r["instance"], p, d["n_sites"], d["boundary"])
print(n, "files agree unless listed above;", miss, "missing;", {k: len(v) for k, v in keys.items()})
