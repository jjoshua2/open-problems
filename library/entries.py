#!/usr/bin/env python3
"""Bring data/entries.csv up to date with the leaderboard repository's open pull requests.

  python3 library/entries.py PATH     # PATH is a clone of quantum-many-body-leaderboard/open-problems

The clone needs the pull request references. In it, run first:

  git fetch origin "+refs/heads/main:refs/up/main" "+refs/pull/*/head:refs/pr/*"
  git ls-remote origin "refs/pull/*/merge" > open.txt

A pull request counts as open when it has a merge reference. The script reads each entry's metadata.yaml,
adds new entries, changes energies that changed and drops pull requests that are closed. It keeps the
hand-written columns, but empties `checks`, `full_energy` and `full_sigma` when the energy changed,
because an older check says nothing about a new state. It prints every entry whose `checks` is empty:
fill those in by hand from the entry's README or its log. Then run library/results.py.
Standard library only.
"""
import csv, re, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FILE = ROOT / "data/entries.csv"
COLS = ["pr", "team", "instance_id", "energy", "sigma", "checks", "full_energy", "full_sigma", "log", "note"]


def field(text, name):
    m = re.search(rf"^{name}:\s*[\"']?([^\s\"'#]+)", text, re.M)
    return m[1] if m and m[1] not in ("null", "None", "~") else ""


def main(clone):
    git = lambda *a: subprocess.run(["git", "-C", clone, *a], capture_output=True, text=True, check=True).stdout
    opened = {m for m in re.findall(r"refs/pull/(\d+)/merge", (Path(clone) / "open.txt").read_text())}
    old = {}
    if FILE.exists():
        for r in csv.DictReader(FILE.open(newline="")):
            old[r["pr"], r["instance_id"]] = r
    rows = []
    for n in sorted(opened, key=int):
        ref = f"refs/pr/{n}"
        try:
            base = git("merge-base", "refs/up/main", ref).strip()
            names = git("diff", "--name-only", base, ref).split("\n")
        except subprocess.CalledProcessError:
            print(f"#{n}: not fetched, skipped", file=sys.stderr)
            continue
        for p in names:
            if not p.endswith("/metadata.yaml"):
                continue
            try:
                meta = git("show", f"{ref}:{p}")
            except subprocess.CalledProcessError:
                continue                     # deleted in this pull request
            inst = field(meta, "instance")
            new = dict(pr=n, team=field(meta, "team"), instance_id=inst,
                       energy=field(meta, "energy_per_site"), sigma=field(meta, "sigma_per_site"))
            r = old.pop((n, inst), None)
            row = {c: "" for c in COLS} | (r or {}) | new
            if r and r["energy"] != new["energy"]:
                row |= dict(checks="", full_energy="", full_sigma="")
                print(f"#{n} {inst}: {r['energy']} is now {new['energy']}")
            elif not r:
                print(f"#{n} {inst}: new, {new['energy']} ({new['team']})")
            rows.append(row)
    for (n, i) in old:
        print(f"#{n} {i}: closed, or no longer holds this cell")
    with FILE.open("w", newline="") as f:
        w = csv.DictWriter(f, COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    todo = [r for r in rows if r["team"] == "jjoshua2" and not r["checks"]]
    print(len(rows), "entries.", len(todo), "of ours without checks:", ", ".join("#" + r["pr"] for r in todo))


if __name__ == "__main__":
    main(sys.argv[1])
