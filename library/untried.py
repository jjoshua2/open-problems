#!/usr/bin/env python3
"""Bring data/untried.csv and the two status tables of UNTRIED.md up to date.

  python3 library/untried.py     # after library/progress.py and library/entries.py

data/untried.csv holds the leaderboard rows that had no entry of ours on 2026-12-23. Listed values come
from data/progress.csv, rival entries from data/entries.csv and our states from data/our-results.csv.
In UNTRIED.md it rewrites the numbers of the family table (the last column is written by hand and kept)
and the table of other teams' entries. Standard library only.
"""
import csv, math, re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
UP = "https://github.com/quantum-many-body-leaderboard/open-problems/pull/"
FAMILIES = [("Electron gas, 3D", ["HEG3D"]), ("Hydrogen chains and sheets", ["Hchain", "Hsheet"]), ("Hubbard", ["Hubbard"]),
            ("J1-J2", ["J1J2"]), ("Heisenberg", ["Heisenberg"]), ("Transverse-field Ising", ["TFIsing"]),
            ("Electron gas, 2D", ["HEG2D"]), ("Shastry-Sutherland", ["ShastrySutherland"]), ("t-J", ["tJ"]), ("Impurity", ["Impurity"])]
STAGE = {"entered": "entered", "not submitted": "state, not entered", "started": "claimed"}


def read(name):
    with (ROOT / "data" / name).open(newline="") as f:
        return list(csv.DictReader(f))


def show(e, s):
    if e in ("", None):
        return "none listed"
    e, s = float(e), float(s or 0)
    if not s:
        return f"{e:.10f}".rstrip("0")
    d = max(0, 1 - math.floor(math.log10(s)))
    return f"{e:.{d}f}({round(s * 10 ** d)})"


def main():
    listed = {r["instance_id"]: r for r in read("progress.csv")}
    ours = {r["instance_id"]: r for r in read("our-results.csv")}
    rivals = defaultdict(list)
    for r in read("entries.csv"):
        if r["team"] != "jjoshua2":
            rivals[r["instance_id"]].append(r)
    rows, gone = read("untried.csv"), []
    for x in rows:
        i = x["instance"]
        if i not in listed:
            gone.append(i)
            continue
        q = listed[i]
        if q["listed_energy"] and (not x["to_beat"] or abs(float(q["listed_energy"]) - float(x["to_beat"])) > 1e-9):
            print("listed value changed:", i, x["to_beat"], "->", q["listed_energy"])
            x["to_beat"], x["error"] = q["listed_energy"], q["listed_sigma"]
        x["official_entry_by"] = q["entry_by_others"]
        r = sorted(rivals[i], key=lambda r: float(r["energy"]))
        x["rival_prs"] = " ".join(sorted(("#" + a["pr"] for a in r), key=lambda n: int(n[1:])))
        x["best_open_rival"], x["best_open_rival_error"] = (r[0]["energy"], r[0]["sigma"]) if r else ("", "")
        o = ours.get(i)
        x["our_stage"] = STAGE[o["status"]] if o else ""
        x["our_energy"], x["our_error"] = (o["energy"], o["sigma"]) if o else ("", "")
        x["our_pr"] = "#" + o["pr"] if o and o["pr"] else ""
    with (ROOT / "data/untried.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    if gone:
        print("no longer open problems:", gone)

    page = (ROOT / "UNTRIED.md").read_text()
    total = Counter()
    for name, models in FAMILIES:
        x = [r for r in rows if r["model"] in models]
        c = Counter(r["our_stage"] for r in x)
        v = [len(x), c["entered"], c["state, not entered"], c["claimed"], c[""], sum(bool(r["rival_prs"]) for r in x)]
        total.update(dict(enumerate(v)))
        cells = " | ".join(str(a or "") for a in v)
        page, n = re.subn(rf"^\| {re.escape(name)} \|(?: *\d* \|){{6}}", lambda m: f"| {name} | {cells} |", page, flags=re.M)
        assert n == 1, name
    page = re.sub(r"^\| \*\*All\*\* \|.*$", "| **All** | " + " | ".join(f"**{total[k]}**" for k in range(6)) + " |  |", page, flags=re.M)
    head = "| Cell | Listed value | Best open entry | PR | Ours |\n|---|---:|---:|---|---|\n"
    table = []
    for i in sorted(i for i in rivals if rivals[i] and i in listed):
        r = min(rivals[i], key=lambda r: float(r["energy"]))
        o, q = ours.get(i), listed[i]
        if o and o["status"] == "entered":
            continue
        own = "claimed" if o else "free"
        if o and o["energy"]:
            gap, width = float(o["energy"]) - float(r["energy"]), 2 * math.hypot(float(o["sigma"] or 0), float(r["sigma"] or 0))
            own = show(o["energy"], o["sigma"]) + (", **below the rival**" if gap < -width else ", above the rival" if gap > width else ", level")
        table.append(f"| {i} | {show(q['listed_energy'], q['listed_sigma'])} | {show(r['energy'], r['sigma'])} | [#{r['pr']}]({UP}{r['pr']}) ({r['team']}) | {own} |")
    a = page.index(head) + len(head)
    b = page.index("\n\n", a)
    (ROOT / "UNTRIED.md").write_text(page[:a] + "\n".join(table) + page[b:])
    print(dict(zip(["rows", "entered", "state", "claimed", "untouched", "rivals"], (total[k] for k in range(6)))), len(table), "cells with a rival and no entry of ours")


if __name__ == "__main__":
    main()
