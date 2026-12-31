"""Every row of the result table in ../REPORT.md: recomputed from the floors, rounded down, against the benchmark's best energies.

    python3 table.py ../REPORT.md        (reads /tmp/gaps.py for energies and registered floors)"""
import re
import sys
from decimal import ROUND_FLOOR, Decimal as D
sys.dont_write_bytecode = True
sys.path.insert(0, "/tmp")
import gaps
# my own floors (mine.cpp, before rounding), and the two old floors that the lines use
new = {("14", "0.55"): "-0.503950319325833", ("14", "0.6"): "-0.509157478098291", ("16", "0.5"): "-0.510117012933734", ("16", "0.55"): "-0.503950319325833",
       ("16", "0.6"): "-0.509157478098291", ("18", "0.5"): "-0.510117012933734", ("18", "0.55"): "-0.503950319325833", ("18", "0.6"): "-0.509157478098291",
       ("20", "0.5"): "-0.510117134886059", ("20", "0.6"): "-0.509157720382496", ("24", "0.5"): "-0.511187821558679", ("24", "0.6"): "-0.509423861901701"}
new = {k: D(v) for k, v in new.items()}
old = {"0.4": D("-0.551301"), "0.5": D("-0.508859127")}      # replay/squares.log: "square14_1-2 proved -0.508859127" (the table quotes -0.5088591, rounded UP)
down = lambda x: x.quantize(D("1e-7"), ROUND_FLOOR)
for l in open(sys.argv[1]):
    m = re.match(r"\| (\d+) x \d+( open)? \| ([\d.]+) \| (-[\d.]+) \| (-[\d.]+) \| (.*?) \| (.*?) \| (.*?) \|", l)
    if not m:
        continue
    L, is_open, J2, before, floor, how, energy, gap = m.groups()
    j = D(J2)
    if is_open:
        mine = new[str(2 * int(L)), J2]
    elif (L, J2) in new:
        mine = new[L, J2]
    else:
        a = ("0.4", old["0.4"]) if j < D("0.5") else ("0.5", new[L, "0.5"])
        b = ("0.5", old["0.5"] if L == "14" else new[L, "0.5"]) if j < D("0.5") else ("0.55", new[L, "0.55"])
        t = (j - D(a[0])) / (D(b[0]) - D(a[0])); mine = (1 - t) * a[1] + t * b[1]
    name = f"J1J2/square_{int(L)**2}_{'O' if is_open else 'P'}_{J2}"
    e, r = gaps.E.get(name), gaps.best.get(name)
    ok = D(floor) <= mine and down(mine) - D(floor) <= D("2e-7") and (e is None or D(floor) < D(repr(e)))
    print(f"{name:26s} table {floor:12s} mine {down(mine)} old {before} registry {r[0] if r else '-'} best energy {e} gap {'' if e is None else round(e - float(floor), 7)} table gap {gap}", "ok" if ok else "<<<<<< NOT ESTABLISHED as printed, proved %.10f" % mine, flush=True)
