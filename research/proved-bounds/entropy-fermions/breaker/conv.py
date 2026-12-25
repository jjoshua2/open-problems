"""Every row of ../floors.csv against the benchmark's own instance file (public repository, files under DATA): lattice, boundary, electron numbers, couplings, other terms;
and every printed floor against every energy stored there (per site = energy / n_sites)."""
import csv, json, sys
from fractions import Fraction as Fr
import table as t
DATA = "/tmp/ef_ref/official/lb/data/"
bad = 0; kinds = {}; near = []; types = {}
for row in csv.DictReader(open(t.HERE + "floors.csv")):
    name = row["instance"]; d = json.load(open(DATA + name + ".json")); kind, par, N, nf, bc, (a, b), V = t.parse(name); p = dict(d["params"]); msg = []
    if d["instance_id"] != name or d["n_sites"] != V or d["boundary"] != bc: msg.append("name, size or boundary")
    lat = d["lattice"]
    if lat not in ("square", "chain", f"rectangular-{a}x{b}"): msg.append("lattice " + lat)
    if kind == "tj":
        if p.pop("N_up") + p.pop("N_dn") != N or abs(p.pop("J") - float(par[0])) > 1e-9 or p.pop("t") != 1 or p.pop("nn_term") is not True: msg.append("t-J parameters")
    else:
        if p.pop("Nf") != nf or p.pop("U") != float(par[0]) or p.pop("t2", 0) != float(par[1]) or p.pop("t1", 1) != 1: msg.append("Hubbard parameters")
    if any(v for v in p.values()): msg.append(f"further parameters {p}")
    f = float(row["floor"]); e = sorted((r["energy"] / V, r["method"], r["bound_type"]) for r in d["rows"])
    low = [x for x in e if x[2] in ("variational", "exact")]
    for x in e:
        if x[0] <= f: msg.append(f"energy {x} below the floor {f}")
    if low: near.append(((low[0][0] - f) / abs(low[0][0]), name, low[0]))
    ex = [x for x in e if x[2] == "exact"]
    if ex: print(f"exact: {name:34s} E/V {ex[0][0]:.9f}  floor {f:.6f}  {ex[0][1]}")
    if row["best_energy"] and low and abs(float(row["best_energy"]) - low[0][0]) > 2e-6: print(f"   best energy differs: {name} table {row['best_energy']} file {low[0]}")
    if msg: bad += 1; print(name, msg)
    types[kind, bc] = types.get((kind, bc), 0) + 1
    if d.get("cluster"): print("   cluster:", name, "|", d["cluster"][:150])
print(sum(types.values()), "rows", types, "with a mismatch:", bad); print("smallest gaps:", *[f"{100 * g:.2f}% {n}" for g, n, _ in sorted(near)[:6]], sep="\n   ")
