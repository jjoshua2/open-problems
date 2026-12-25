"""Check the 213 molecular rows against the official QMBL files, not against the package's own copy.

Usage: audit_inputs.py OFFICIAL_CLONE PACKAGE_DIR REGISTRY_MD BEST_CSV
Standard library only; every energy test is in exact rationals.
"""
import csv, hashlib, json, re, sys
from collections import Counter
from decimal import Decimal
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

official, package, registry, best = map(Path, sys.argv[1:5])
SYMBOLS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar").split()
CHARGE = {s: i + 1 for i, s in enumerate(SYMBOLS)}
BOHR = Decimal("0.52917721092")  # RULES.md 13.1: 1 A = 1/0.52917721092 bohr
KNOWN = {"formula", "name", "charge", "N_up", "N_dn", "basis", "geometry", "geometry_source", "geometry_label"}

rows = json.load(open(package / "united_registered.json"))
raw = {x["id"]: x for x in json.load(open(package / "molecule_raw_params.json"))}
floors = {(a["Z"], a["N"], a["spin"]): a for a in json.load(open(package / "atomic_floors.json"))}
reg = {}
for line in registry.read_text().splitlines():
    if "| MOLECULE-UNITED-ATOM |" in line:
        c = [x.strip() for x in line.strip("|").split("|")]
        assert c[0] not in reg
        reg[c[0]] = (Q(c[1].split()[0]), Q(c[2]))
bestrows = {r["instance"]: r for r in csv.DictReader(open(best))}

problems, notes = [], Counter()
minslack = None
assert len(rows) == len({r["id"] for r in rows}) == 213
for r in rows:
    i = r["id"]
    def need(ok, what):
        if not ok:
            problems.append((i, what))
    blob = (official / "data" / (i + ".json")).read_bytes()
    need(hashlib.sha1(b"blob %d\0" % len(blob) + blob).hexdigest() == r["source_sha"] == raw[i]["source_sha"], "blob hash")
    doc = json.loads(blob, parse_float=Decimal)
    p = doc["params"]
    need(json.loads(raw[i]["raw_params"], parse_float=Decimal) == p, "package params differ from official")
    need(doc["instance_id"] == i and doc["model"] == "Molecule" and doc["boundary"] == "O", "identity")
    need(set(p) <= KNOWN, f"unknown parameter {set(p) - KNOWN}")
    need(all(set(g) == {"el", "r"} and len(g["r"]) == 3 for g in p["geometry"]), "geometry keys")
    tail = re.fullmatch(r"Molecule/.+_q(-?\d+)_s(\d+)_([a-z0-9]+)", i)
    need(tail is not None, "id carries a variant or frozen core")
    q, s, basis = int(tail[1]), int(tail[2]), tail[3]
    Zs = [CHARGE[g["el"]] for g in p["geometry"]]
    X = [[Q(x) for x in g["r"]] for g in p["geometry"]]
    Z, N = sum(Zs), p["N_up"] + p["N_dn"]
    need(q == p["charge"] == Z - N and s == p["N_up"] - p["N_dn"] and N == doc["n_electrons"], "charge or spin")
    need(re.sub(r"[^a-z0-9]", "", p["basis"].lower()) == basis == re.sub(r"[^a-z0-9]", "", r["basis"].lower()), "basis")
    need((r["Z"], r["N"], r["spins"]) == (Z, N, [p["N_up"], p["N_dn"]]), "row sector")

    # Units: a diatomic id states R in bohr; a g<hash> id fixes every distance in bohr; and where the source
    # text prints angstrom coordinates in full, converting them must give the stored ones.
    dist = lambda a, b: Decimal((lambda d: d.numerator)(sum((u - v) ** 2 for u, v in zip(a, b)))) / Decimal(sum((u - v) ** 2 for u, v in zip(a, b)).denominator)
    label = i.split("/")[1].split("_q")[0].split("-", 1)[1]
    pairs = [(a, b) for a in range(len(X)) for b in range(a)]
    if re.fullmatch(r"R[\d.]+", label):
        need(len(X) == 2 and abs(dist(X[0], X[1]).sqrt() - Decimal(label[1:])) < Decimal("1e-4"), "R label is not the bohr distance")
        notes["unit: R label"] += 1
    elif re.fullmatch(r"g[0-9a-f]{6}", label):
        words = sorted("-".join(sorted((p["geometry"][a]["el"], p["geometry"][b]["el"]))) + f":{dist(X[a], X[b]).sqrt():.4f}" for a, b in pairs)
        need(hashlib.sha256(";".join(words).encode()).hexdigest()[:6] == label[1:], "geometry hash")
        notes["unit: g hash"] += 1
    else:
        notes["unit: named geometry (see hf_compare)"] += 1

    # nuclear repulsion, from scratch with integer square roots
    V = Q(0)
    for a, b in pairs:
        d = sum((u - v) ** 2 for u, v in zip(X[a], X[b]))
        need(d > 0, "coincident nuclei")
        k = isqrt(10**24 * d.denominator // d.numerator)
        need(k * k * d <= 10**24, "distance floor")
        V += Q(Zs[a] * Zs[b] * k, 10**12)
    a = floors[Z, N, s]
    need(0 <= a["atomic_spin"] <= s and (s - a["atomic_spin"]) % 2 == 0, "spin transfer")
    L = Q(a["bound"]) + V
    need(a == r["atomic_floor"] and V == Q(r["nuclear_lower_exact"]) and L == Q(r["lower_total"]) == N * Q(r["lower_per_electron"]), "total")
    need(reg.get(i) == (L / N, L), "registry markdown")
    b = bestrows.get(i)
    need(b is not None and Q(b["storage_total_lower_exact"]) >= L, "best index")
    if b and b["proof_key"] != "MOLECULE-UNITED-ATOM":
        notes["best index now lists another proof"] += 1
    # every energy on the official instance, whatever its kind, must be above the bound
    for e in doc["rows"]:
        if e["energy"] is not None:
            slack = Q(e["energy"]) - L
            need(slack > 0, f"listed energy {e['energy']} is below the bound")
            if minslack is None or slack / abs(Q(e["energy"])) < minslack[0]:
                minslack = (slack / abs(Q(e["energy"])), i)
    notes["basis " + p["basis"]] += 1
need(set(reg) == {r["id"] for r in rows}, "registry set")
print("rows", len(rows), "registry rows", len(reg))
for k, v in sorted(notes.items()):
    print(f"  {k}: {v}")
print("smallest relative distance to a listed energy: %.4f  %s" % (float(minslack[0]), minslack[1]))
print("PROBLEMS", len(problems))
for x in problems:
    print("  ", *x)
sys.exit(bool(problems))
