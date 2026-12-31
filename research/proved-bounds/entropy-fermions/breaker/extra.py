"""Cells of the benchmark that these certificates also cover but floors.csv does not list; same slack and rounding as in table.py.  Writes extra.csv.
288 sites: the square-shaped torus (12, 12), (12, -12), the only one with a^2 + b^2 = 288; its free energy from the real-space matrix."""
import csv, json
import numpy as np
import table as t, geometry as g, states as s
DATA = "/tmp/ef_ref/official/lb/data/"; reg = {r["instance"]: float(r["physical_lower_decimal"]) for r in csv.DictReader(open("/tmp/ri2/BEST_CERTIFIED_LOWER_BOUNDS.csv"))}; out = []
def best(name): d = json.load(open(DATA + name + ".json")); return min((r["energy"] / d["n_sites"] for r in d["rows"] if r["bound_type"] in ("variational", "exact")), default=None)
for name in ("Hubbard/square_64_PO_32_8", "Hubbard/square_16_O_7_8", "Hubbard/square_16_O_8_8", "tJ/square_16_O_h2_J0.4"):
    w, how = t.floor(name, t.SLACK); out.append((name, t.down(w), best(name), reg.get(name), how))
assert [(a, b) for a in range(1, 18) for b in range(a, 18) if a * a + b * b == 288] == [(12, 12)]
cell = s.Cell((12, 12), (12, -12)); assert cell.V == 288 and g.distinct(t.C["U8"]["S"], (12, 12), (12, -12)); h = np.zeros((288, 288))
for i, j, _ in cell.bonds(((1, 0), (0, 1))): h[i, j] -= 1; h[j, i] -= 1
free = 2 * np.linalg.eigvalsh(h)[:120].sum() / 288 - 1e-10; f8 = t.C["U8"]["v"] - t.SLACK + float(t.C["U8"]["mu"]) * 240 / 288
for U in (2, 4, 6): name = f"Hubbard/square_288_P_120_{U}"; out.append((name, t.down(free * (1 - U / 8) + f8 * U / 8), best(name), reg.get(name), f"line from the exact energy at U = 0 ({free:.6f}) to U8 ({f8:.6f})"))
w = csv.writer(open("extra.csv", "w", newline="")); w.writerow(["instance", "floor", "best_energy", "registered_now", "from"]); w.writerows(out)
for o in out: print(*o, sep=" | "); assert o[2] is None or float(o[1]) < o[2]
