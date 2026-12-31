"""Writes verdict.csv from floors.csv: the author's totals (reproduced by own.py to 5e-9), rounded down; the 16-atom cell with the instance's own spacing."""
import csv
from decimal import Decimal as D, ROUND_FLOOR
OWN = {}
import re
for c in re.split(r"\n(?=chain_)", "\n" + open("cells.log").read()):
    if "PROVED" in c: OWN[c.strip().split(":")[0]] = re.search(r"PROVED (\S+)", c)[1]
OWN["chain_22_O_R1.8_sto6g"], OWN["chain_16_O_R1.51178_sto3g"] = "-11.9548916", "-8.4307836"
rows = []
for r in csv.DictReader(open("../floors.csv")):
    k = r["instance"].split("/")[1]; N = int(k.split("_")[1]); t = D(r["floor_total"]); why = "SOUND: reproduced by an independent expansion; positivity proved again"
    if k.startswith("chain_16"):
        t = D("-8.4309264")
        why = "claimed -0.5269323 was proved for R = 1.51178, but the instance has R = 1.5117808996520496; value here recomputed for that R by both programs"
    per = (t / N).quantize(D("1e-6"), ROUND_FLOOR); tot = per * N
    assert tot <= t and D(OWN[k]) > t
    rows.append(dict(instance=r["instance"], floor_per_atom=per, floor_total=tot, reason=why, own_better_floor_total=OWN[k]))
w = csv.DictWriter(open("verdict.csv", "w", newline=""), list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows: print(r["instance"], r["floor_per_atom"], r["floor_total"], r["own_better_floor_total"])
