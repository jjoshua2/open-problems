"""Writes bounds.csv and the second half of RESULTS.md: every cell whose best registered floor is proved in this folder.

    python3 table.py /path/to/research-index          a checkout of the branch research-index

Reads CERTIFIED_LOWER_BOUNDS.md (floors, exact values), generate_best_lower_bounds.py (its parser) and data/progress.csv (best known
energies, listed or ours, in the unit of the floor) from there. Floors of other authors are only counted.
"""
import collections
import csv
import importlib.util
import os
import re
import subprocess
import sys
from decimal import ROUND_FLOOR, Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
MARK = "<!-- everything below is written by table.py -->"
FOLDER = {"QD": "quantum-dot", "STO": "atoms-sto3g", "HOL": "holstein", "HOL-C": "holstein", "CG": "chains", "MAG": "magnets", "SOS": "squares",
          "SOS-line": "squares", "SOS-W": "squares-wide", "RPC": "open-squares", "SOS-O": "open-squares", "SOS-R": "square-range", "ENT": "entropy",
          "ENT16K": "entropy", "FSOS": "fermions", "BSOS": "bose-hubbard", "FENT": "entropy-fermions", "FSOS-W": "fermions-wide", "TFIS-RPC": "ising",
          "ZPF": "dilute-gas", "PQGT": "hydrogen-chains", "HUB-RANGE": "fermions-cells",
          # our certificates proved again by other agents with corrected rounding or libm error bounds
          "ENT-CORRECTED": "entropy", "ENT16-CORRECTED": "entropy", "ENT16K-CORRECTED": "entropy", "FENT-CORRECTED": "entropy-fermions",
          "BOSE-BSOS": "bose-hubbard", "HEG-ZPF": "dilute-gas", "HEG3D-ZPF": "dilute-gas", "HEG2D-ZPF": "dilute-gas"}
UNIT = {"QDot2D": "Ha, total", "Atom": "Ha, total", "Holstein": "t, total", "Hubbard": "t per site", "tJ": "t per site", "BoseHubbard": "J per site",
        "TFIsing": "J per site", "HEG3D": "Ha per electron", "HEG2D": "Ha per electron", "Hchain": "Ha per atom"}
TITLE = {"QDot2D": "Quantum dots", "Atom": "Atoms", "Holstein": "Holstein rings", "Heisenberg": "Heisenberg magnets", "J1J2": "J1-J2 magnets",
         "ShastrySutherland": "Shastry-Sutherland magnets", "Hubbard": "Hubbard model", "tJ": "t-J model", "BoseHubbard": "Bose-Hubbard model",
         "TFIsing": "Transverse-field Ising model", "HEG3D": "Electron gas in 3D", "HEG2D": "Electron gas in 2D", "Hchain": "Hydrogen chains"}


BOTH = "QDot2D", "Atom", "Holstein"            # both sides are proved: the upper half of RESULTS.md has them


def main(index):
    spec = importlib.util.spec_from_file_location("generate", os.path.join(index, "generate_best_lower_bounds.py"))
    generate = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(generate)
    best, *_ = generate.select(open(os.path.join(index, "CERTIFIED_LOWER_BOUNDS.md"), encoding="utf-8").read())
    commit = subprocess.run(["git", "-C", index, "rev-parse", "--short=10", "HEAD"], capture_output=True, text=True).stdout.strip()
    energy = {}
    for r in csv.DictReader(open(os.path.join(index, "data/progress.csv"))):
        found = [float(x) for x in (r["listed_energy"], r["our_energy"]) if x]
        energy[r["instance_id"]] = min(found) if found else None
    rows, others = [], 0
    for name, b in best.items():
        key = re.match(r"[A-Z0-9a-z]+(-[A-Za-z]\w*)?", b["method"])[0]
        family = name.split("/")[0]
        if key not in FOLDER:
            others += 1
            continue
        low, e = b["physical"], None if family in BOTH else energy.get(name)
        text = str((Decimal(low.numerator) / Decimal(low.denominator)).quantize(Decimal(1).scaleb(-14 if "total" in UNIT.get(family, "") else -8), ROUND_FLOOR))
        gap = None if e is None or e == 0 else 100 * (e - float(low)) / abs(e)
        rows.append((family, name, text, e, gap, FOLDER[key], b["method"].replace("|", "/")))
    rows.sort(key=lambda r: (list(TITLE).index(r[0]), re.sub(r"\d+", lambda k: k[0].zfill(6), r[1])))
    with open(os.path.join(HERE, "bounds.csv"), "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(("instance_id", "lower_bound", "unit", "folder", "proof", "best_energy", "gap_percent"))
        for family, name, text, e, gap, folder, key in rows:
            out.writerow((name, text, UNIT.get(family, "S.S per site"), folder, key, "" if e is None else e, "" if gap is None else f"{max(gap, 0):.3g}"))
    show = lambda g: f"{g:.1f}%" if g >= 0.95 else f"{g:.2g}%" if g > 1e-9 else "0"
    lines = [MARK, "", "## All floors proved here", "",
             f"{len(rows)} cells whose best registered floor comes from this folder, or from a proof of this folder that other agents proved again with stricter error bounds (keys with CORRECTED, BOSE-BSOS) or sharpened (HEG..-ZPF) (registry at commit `{commit}` of `research-index`; {others} more cells have floors by others or by",
             "methods kept elsewhere). The gap is the distance from the floor to the best energy we know, listed or ours; that energy is an upper value from sampling or",
             "from a calculation, not proved here. `bounds.csv` has the same rows.", "",
             "| system | cells | smallest gap | middle | largest | folders |", "| --- | ---: | ---: | ---: | ---: | --- |"]
    groups = collections.OrderedDict()
    for r in rows:
        groups.setdefault(r[0], []).append(r)
    for family, rs in groups.items():
        g = sorted(max(r[4], 0) for r in rs if r[4] is not None)
        cells = " | ".join(show(x) for x in (g[0], g[len(g) // 2], g[-1])) if g else "both sides proved, see above |  | "
        lines.append(f"| {TITLE[family]} | {len(rs)} | {cells} | {', '.join(sorted({f'`{r[5]}`' for r in rs}))} |")
    for family, rs in groups.items():
        if family in BOTH:
            continue
        lines += ["", f"### {TITLE[family]} ({UNIT.get(family, 'S.S per site')})", "", "| instance | floor | best energy | gap | proof |", "| --- | ---: | ---: | ---: | --- |"]
        for _, name, text, e, gap, folder, key in rs:
            lines.append(f"| {name} | {text} | {'none' if e is None else f'{e:.6f}'} | {'' if gap is None else show(max(gap, 0))} | {key} |")
    path = os.path.join(HERE, "RESULTS.md")
    top = open(path, encoding="utf-8").read().split(MARK)[0]
    with open(path, "w", encoding="utf-8") as f:
        f.write(top.rstrip("\n") + "\n\n" + "\n".join(lines) + "\n")
    print(len(rows), "rows;", others, "cells by others;", "\n".join(lines[8:9 + len(groups) + 1]))


if __name__ == "__main__":
    main(sys.argv[1])
