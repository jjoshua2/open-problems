#!/usr/bin/env python3
"""Redraw the tables of RESULTS.md, from "Evidence behind" to the end.

  python3 library/results.py

Reads data/entries.csv (see library/entries.py), data/our-results.csv (states without an entry) and
data/progress.csv (the leaderboard's listed values). The text above the RESULTS marker is written by hand.
Standard library only.
"""
import csv, math, re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
UP = "https://github.com/quantum-many-body-leaderboard/open-problems/pull/"
US = "jjoshua2"
CHECKS = {   # code in data/entries.csv: words in the table, strongest first
    "exact": "tensor network or exact, no sampling error",
    "upstream pair": "own verifier runs, full first and second samplers reported",
    "patched pair": "both samplers with the burn-in fix",
    "patched two seeds": "two full runs with modified verifier, see separate cross-checks",
    "patched first twice": "first sampler twice with modified verifier",
    "first twice": "first sampler twice",
    "two seeds unknown": "two full runs, sampler variants undocumented",
    "short failed": "failed short run, see later check",
    "full x2": "two reported full runs, protocol needs review",
    "fast x2": "two accelerated runs with the first sampler",
    "fast x2, second needed": "two accelerated runs with the first sampler, second sampler required by the archived checks",
    "fast x2, failed": "two accelerated runs, failed checks",
    "short warm-up": "reported short warm-up, provisional",
    "warm-up unclear": "reduced run, warm-up unconfirmed",
    "full x2, own code": "two full-budget runs, both passed, with our own fast code for the state",
    "full x1": "one full verifier run by us",
    "full x1, own code": "one full-budget run with our own fast code for the state",
    "full x2, seeds disagree": "two full verifier runs by us that disagree",
    "full x2, failed": "two full verifier runs by us, a gate fails",
    "short run": "one short verifier run by us, or our sampling pooled with one",
    "own sampling": "our own sampling, no verifier run",
    "sampling with unreliable sigma": "own sampling, **unreliable uncertainty**",
    "": "not recorded",
}
FAMILIES = ["HEG2D", "HEG3D", "Hubbard", "tJ", "Heisenberg", "J1J2", "ShastrySutherland", "TFIsing", "Impurity", "Hchain"]
START = "<!-- BEGIN RESULTS (made by library/results.py, don't edit below) -->"


def read(name):
    with open(ROOT / "data" / name, newline="") as f:
        return list(csv.DictReader(f))


def num(x):
    return float(x) if x not in ("", None) else None


def show(i, e, s=None):
    if i.startswith("HEG"):
        return f"{e * 1e6:.1f}" + (f" ± {s * 1e6:.1f}" if s else "")
    if not s:
        return (f"{e:.11f}" if i.startswith("Impurity") else f"{e:.10f}").rstrip("0")
    d = max(0, 1 - math.floor(math.log10(s)))
    return f"{e:.{d}f} ± {s:.{d}f}"


def pr(n):
    return f"[#{n}]({UP}{n})"


def order(i):
    name = i.split("/")[1]
    return (re.match(r"[a-zA-Z]+", name)[0] if not i.startswith("HEG3D") else "",
            [float(x) for x in re.findall(r"(?<![a-zA-Z\d])-?\d+\.?\d*|\d+\.?\d*", name)])


def quoted(r):
    """The number to quote: our full runs' value for the same state if there is one."""
    if r["full_energy"]:
        return num(r["full_energy"]), num(r["full_sigma"])
    return num(r["energy"]), num(r["sigma"])


def link(src):
    if src.startswith("log/"):
        return f"[log]({src})"
    if src.startswith("claims/"):
        return f"[claim]({src})"
    return src


def main():
    listed = {r["instance_id"]: r for r in read("progress.csv")}
    entries = read("entries.csv")
    with (ROOT / "audit" / "checkpoints.csv").open(newline="") as f:
        archived = {(r["pr"], r["instance"]): r for r in csv.DictReader(f)}
    ours, rivals = defaultdict(list), defaultdict(list)
    for r in entries:
        (ours if r["team"] == US else rivals)[r["instance_id"]].append(r)
    prs = {r["pr"] for r in entries if r["team"] == US}
    official = read("official.csv")
    out = [START, "", "## Measured officially", "",
           f"The leaderboard's own runs verified {len(official)} of our results. \"Beat\" is the listed value at that time.", "",
           "| System | PR | Measured | Beat | New record | Date | Lowest open entry of ours now |", "|---|---|---:|---:|---|---|---|"]
    for r in official:
        i = r["instance_id"]
        low = min(ours.get(i, []), key=lambda x: quoted(x)[0], default=None)
        out.append(f"| {i} | {pr(r['pr'])} | {show(i, num(r['energy']), num(r['sigma']))} | "
                   f"{show(i, num(r['beat']), num(r['beat_sigma'])) if r['beat'] else 'first value'} | {r['record'] or 'no'} | {r['measured']} | "
                   + (f"{pr(low['pr'])}, {show(i, *quoted(low))}" if low else "") + " |")
    out += ["", f"## Evidence behind the {sum(map(len, ours.values()))} open entries", "",
           f"One pull request can hold several cells: {len(prs)} pull requests cover {len(ours)} cells.", "",
           "| Evidence | Entries |", "|---|---:|"]
    count = Counter(r["checks"] for rs in ours.values() for r in rs)
    if unknown := set(count) - CHECKS.keys():
        raise ValueError(f"Unknown evidence labels {sorted(unknown)}")
    out += [f"| {t} | {count[k]} |" for k, t in CHECKS.items() if count[k]]
    out += ["", f"([#88]({UP}88) is a schema change, not an entry.)", "", "## Every system with an entry", "",
            "HEG energies are in µHa per electron, with rs the last number in the name. Other energies are per site, or "
            "per atom for chains, and Impurity energies are totals. \"To beat\" is the best variational value in the "
            "official data in [the map snapshot](data/progress.csv). \"Live entry\" refers to the table snapshot. Bold numbers under "
            "\"Evidence\" come from full runs. Check the [audit](VERIFIER_AUDIT.md) before quoting them. \"Margin\" is in combined standard "
            "errors, from the full runs where there are any, and the leaderboard asks for more than 2. A large margin from "
            "weak evidence is still weak evidence. Rival numbers are the other teams' own, not checked by us.", ""]
    lower = []
    for fam in FAMILIES + sorted({i.split("/")[0] for i in ours} - set(FAMILIES)):
        cells = sorted((i for i in ours if i.split("/")[0] == fam), key=order)
        if not cells:
            continue
        out += [f"### {fam}", "", "| System | To beat | Live entry | PR | Margin | Evidence | Log, better states, rivals, warnings |",
                "|---|---:|---:|---|---:|---|---|"]
        for i in cells:
            best, *rest = sorted(ours[i], key=lambda r: quoted(r)[0])
            e, s = num(best["energy"]), num(best["sigma"])
            q, qs = quoted(best)
            ref = listed.get(i, {})
            le, ls = num(ref.get("listed_energy")), num(ref.get("listed_sigma"))
            if fam == "Impurity":
                margin, beat = "see note", "see note"
            elif any(o["instance_id"] == i and num(o["energy"]) == le for o in official):
                beat, width = show(i, le, ls) + " (ours)", math.hypot(qs or 0, ls or 0)
                margin = f"{(le - q) / width:.1f}"
            elif i not in listed:
                margin, beat = "closed by exact row", "exact value"
            elif le is None:
                margin, beat = "first state", "no value listed"
            else:
                beat = show(i, le, ls)
                width = math.hypot(qs or 0, ls or 0)
                margin = f"{(le - q) / width:.1f}" if width else ("below" if q < le else "above")
            if best["checks"] == "sampling with unreliable sigma":
                margin = "unreliable"
                s = None  # The note gives the nominal error and why it is unreliable.
            ev = CHECKS[best["checks"]] + (f": **{show(i, q, qs)}**" if best["full_energy"] else "")
            if best["checks"].startswith("fast x2"):
                ev += " · [scorecards](audit/followup/accelerated.csv)"
            record = archived.get((best["pr"], i))
            if record and record["category"] != "exact-ising-rechecked":
                # A PR can change in place. These warnings describe historical evidence only.
                if record["category"] in ("spin-short-burn", "hubbard-possible-short-burn"):
                    if num(best["energy"]) == num(record["submitted"]):
                        ev = "**[Review warm-up](VERIFIER_AUDIT.md)** · " + ev
                else:
                    ev += " · [check kernel and weights](VERIFIER_AUDIT.md)"
            notes = [link(best["log"])] if best["log"] else []
            if best["note"]:
                notes.append(best["note"])
            for r in rest:
                notes.append(f"{pr(r['pr'])} also open, at {show(i, *quoted(r))}")
            for r in sorted(rivals.get(i, []), key=lambda r: num(r["energy"])):
                re_, rs = num(r["energy"]), num(r["sigma"])
                gap, w = q - re_, 2 * math.hypot(rs or 0, qs or 0)
                word = "**lower than ours**" if gap > w else "level with ours" if abs(gap) <= w else "higher"
                lower += [(i, r["pr"])] if gap > w else []
                notes.append(f"rival {pr(r['pr'])} ({r['team']}) states {show(i, re_, rs)}, {word}")
            out.append(f"| {i.split('/', 1)[1]} | {beat} | {show(i, e, s)} | {pr(best['pr'])} | {margin} | {ev} | {'; '.join(notes)} |")
        out.append("")
    out += ["### States of ours that beat a listed value and are not entered", "",
            "Improved states for cells that already have an entry are in the last column above.", "",
            "| System | To beat | Ours | Evidence | Where | Best open rival |", "|---|---:|---:|---|---|---|"]
    words = {**CHECKS, "accelerated": "accelerated evaluation", "warm-up review": "warm-up review",
             "passed": CHECKS["upstream pair"], "deterministic": "tensor network or exact", "short run": "one verifier run by us",
             "sampling": "our own sampling, or full-budget runs with our own fast code"}
    free = 0
    for r in sorted(read("our-results.csv"), key=lambda r: (r["instance_id"].split("/")[0], order(r["instance_id"]))):
        i = r["instance_id"]
        ref = listed.get(i, {})
        le, ls, e, s = num(ref.get("listed_energy")), num(ref.get("listed_sigma")), num(r["energy"]), num(r["sigma"])
        if r["status"] != "not submitted" or e is None or le is None or le - e <= 2 * math.hypot(s or 0, ls or 0):
            continue
        free += 1
        best = min(rivals.get(i, []), key=lambda x: num(x["energy"]), default=None)
        riv = ""
        if best:
            riv = f"{pr(best['pr'])} ({best['team']}) states {show(i, num(best['energy']), num(best['sigma']))}" + (", **lower than ours**" if num(best["energy"]) < e else "")
        out.append(f"| {i} | {show(i, le, ls)} | {show(i, e, s)} | {words[r['evidence']]} | {link(r['source'])} | {riv} |")
    page = (ROOT / "RESULTS.md").read_text()
    (ROOT / "RESULTS.md").write_text(page.split(START)[0].rstrip() + "\n\n" + "\n".join(out) + "\n")
    print(f"{sum(map(len, ours.values()))} entries, {len(prs)} pull requests, {len(ours)} cells, {free} states not entered")
    print("rivals lower:", ", ".join(f"#{n} {i}" for i, n in lower))
    missing = [r["pr"] for rs in ours.values() for r in rs if not r["checks"]]
    if missing:
        print("no checks recorded for", ", ".join("#" + n for n in missing))


if __name__ == "__main__":
    main()
