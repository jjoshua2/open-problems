"""Instances of the benchmark that a certificate covers but floors.csv does not list."""
import csv, glob, json, os
import table as t
have = {r["instance"] for r in csv.DictReader(open(t.HERE + "floors.csv"))}; reg = {r["instance"]: float(r["physical_lower_decimal"]) for r in csv.DictReader(open("/tmp/ri2/BEST_CERTIFIED_LOWER_BOUNDS.csv"))}
for f in sorted(glob.glob("/tmp/ef_ref/official/lb/data/Hubbard/*.json") + glob.glob("/tmp/ef_ref/official/lb/data/tJ/*.json")):
    d = json.load(open(f)); name = d["instance_id"]
    if name in have: continue
    p = d["params"]
    try:
        q = t.parse(name)
        if q[1][0] < 0: continue
        v, how = t.floor(name)
    except Exception as e: print("skipped", name, type(e).__name__, e); continue
    if v is None: print("no certificate", name); continue
    low = min((r["energy"] / d["n_sites"] for r in d["rows"] if r["bound_type"] in ("variational", "exact")), default=None)
    print(f"{name:50s} floor {v:.6f} best {low if low is None else round(low, 6)} registry {reg.get(name)}  {how}  other parameters {[k for k in p if k not in ('Nf', 'U', 't1', 't2', 't', 'J', 'N_up', 'N_dn', 'nn_term')]}")
