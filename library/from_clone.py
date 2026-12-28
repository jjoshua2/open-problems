#!/usr/bin/env python3
"""Make the file that library/progress.py reads, without the live site.

  python3 library/from_clone.py CLONE out.json DATE    # then: python3 library/progress.py out.json

Use it when https://qmbl.org can't be reached. It starts from the listed values in data/progress.csv and
adds every verified result in the leaderboard repository's results/ folder (ref refs/up/main of CLONE, see
library/entries.py). A verified result that is lower than the listed value becomes the listed value. New or
closed open problems and values listed without a result are not seen this way, so use the live data when you
can. It also writes our own verified
results to data/official.csv, which library/results.py draws. DATE is the day of the newest commit of refs/up/main. Standard library only.
"""
import csv, json, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OFFICIAL = ROOT / "data/official.csv"
COLS = ["instance_id", "pr", "energy", "sigma", "beat", "beat_sigma", "record", "measured", "entry"]


def main(clone, out, date):
    git = lambda *a: subprocess.run(["git", "-C", clone, *a], capture_output=True, text=True, check=True).stdout
    num = lambda s: float(s) if s else None
    targets, entries, seen = {}, [], set()
    for r in csv.DictReader((ROOT / "data/progress.csv").open(newline="")):
        best = dict(energy_per_site=num(r["listed_energy"]), sigma_per_site=num(r["listed_sigma"])) if r["listed_energy"] else None
        targets[r["instance_id"]] = dict(instance_id=r["instance_id"], model=r["family"], best_variational=best,
                                         verifier=dict(supported=r["verifier_can_score"] == "True"))
    for p in git("ls-tree", "-r", "--name-only", "refs/up/main", "results/").split("\n"):
        if not p.endswith(".json"):
            continue
        x = json.loads(git("show", f"refs/up/main:{p}"))
        i = x["instance_id"]
        if not x.get("verified"):
            continue
        entries.append(dict(instance_id=i, team=x["team"], live=True, energy_per_site=x["energy_per_site"],
                            sigma_per_site=x["sigma_per_site"], target_at_measurement=x.get("target_at_measurement"),
                            new_record=x.get("new_record_at_measurement"), measured=x["measured"], entry=x["entry"]))
        seen.add((i, x["team"]))
        t = targets.get(i)
        if t is None:
            print("not in data/progress.csv:", i)
        elif not t["best_variational"] or x["energy_per_site"] < t["best_variational"]["energy_per_site"]:
            print(f"{i}: listed value is now {x['energy_per_site']} ({x['team']})")
            t["best_variational"] = dict(energy_per_site=x["energy_per_site"], sigma_per_site=x["sigma_per_site"])
    for r in csv.DictReader((ROOT / "data/progress.csv").open(newline="")):
        for team in filter(None, r["entry_by_others"].split(";")):
            if (r["instance_id"], team) not in seen:
                entries.append(dict(instance_id=r["instance_id"], team=team, live=True, energy_per_site=None, sigma_per_site=None))
    mine = [e for e in entries if e["team"] == "jjoshua2" and e["energy_per_site"] is not None]
    old = {r["instance_id"]: r for r in csv.DictReader(OFFICIAL.open(newline=""))} if OFFICIAL.exists() else {}
    with OFFICIAL.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(COLS)
        for e in sorted(mine, key=lambda e: e["instance_id"]):
            t = e["target_at_measurement"] or {}
            w.writerow([e["instance_id"], old.get(e["instance_id"], {}).get("pr", ""), e["energy_per_site"], e["sigma_per_site"],
                        t.get("energy_per_site"), t.get("sigma_per_site"), "yes" if e["new_record"] else "", e["measured"], e["entry"]])
            if not old.get(e["instance_id"], {}).get("pr"):
                print("fill in the pull request in data/official.csv:", e["instance_id"])
    Path(out).write_text(json.dumps(dict(targets=list(targets.values()), entries=entries, built=date)))
    print(len(targets), "open problems,", len(entries), "entries")


if __name__ == "__main__":
    main(*sys.argv[1:])
