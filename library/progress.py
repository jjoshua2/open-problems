#!/usr/bin/env python3
"""Redraw the "How far along is every open problem" section of the README.

  python3 library/progress.py                   # uses the live data from qmbl.org
  python3 library/progress.py open-problems.json  # uses a saved copy of it

Reads the leaderboard's list of open problems, data/our-results.csv (edit that one by hand, one row
per problem), data/experiments.jsonl and log/. Writes data/progress.csv, figures/progress-*.svg and the
README text between the PROGRESS markers. Standard library only.
"""
import csv, json, math, re, sys, urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parent.parent
API = "https://qmbl.org/api/open-problems.json"
US = "jjoshua2"

GROUPS = [
    ("Electron gas", [("HEG2D", "2D gas"), ("HEG3D", "3D gas")]),
    ("Lattice models", [("Hubbard", "Hubbard"), ("J1J2", "J1-J2"), ("Heisenberg", "Heisenberg"),
                        ("HubbardHolstein", "Hubbard-Holstein"), ("Holstein", "Holstein"),
                        ("TFIsing", "Transverse-field Ising"), ("tJ", "t-J"),
                        ("ShastrySutherland", "Shastry-Sutherland"), ("BoseHubbard", "Bose-Hubbard"),
                        ("Impurity", "Impurity")]),
    ("Atoms, molecules, solids", [("Molecule", "Molecules"), ("Hchain", "Hydrogen chains"),
                                  ("Hsheet", "Hydrogen sheets"), ("Atom", "Atoms"),
                                  ("QDot2D", "Quantum dots"), ("Solid", "Solids")]),
]
NAMES = {k: n for _, fams in GROUPS for k, n in fams}

# Furthest stage first. A problem has exactly one stage.
STAGES = [
    ("official", "Officially measured"),
    ("passed", "Entered, passed our verifier runs"),
    ("entered", "Entered, weaker evidence"),
    ("progress", "Started, not entered"),
    ("untouched", "Not started"),
    ("unscorable", "Not started, verifier can't score it"),
]
LIGHT = dict(bg="#ffffff", ink="#191919", ink2="#666666", grid="#e7e7e7", axis="#c2c2c2",
             official="#0aac23", passed="#0e3d7e", entered="#338ced", progress="#84b9f3",
             untouched="#c2c2c2", unscorable="#ebebeb",
             helped="#257de0", unclear="#c2c2c2", unresolved="#8157b6", failed="#f47230")
DARK = dict(bg="#191919", ink="#efefef", ink2="#9c9c9c", grid="#303030", axis="#474747",
            official="#0aac23", passed="#cce3fd", entered="#519ced", progress="#1757ac",
            untouched="#5c5c5c", unscorable="#2e2e2e",
            helped="#338ced", unclear="#5c5c5c", unresolved="#c39af4", failed="#e76624")


# ---------------------------------------------------------------- data

def load_api(arg):
    if arg:
        return json.loads(Path(arg).read_text())
    req = urllib.request.Request(API, headers={"User-Agent": "progress.py"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.load(r)


def num(s):
    return float(s) if s not in ("", None) else None


def ours():
    with open(ROOT / "data/our-results.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    seen = Counter(r["instance_id"] for r in rows)
    twice = [i for i, n in seen.items() if n > 1]
    if twice:
        sys.exit(f"data/our-results.csv has more than one row for {twice}")
    for r in rows:
        if r["status"] not in ("entered", "not submitted", "started"):
            sys.exit(f"{r['instance_id']}: unknown status {r['status']!r}")
        if r["evidence"] not in ("", "sampling", "sampling with unreliable sigma", "short run", "passed", "deterministic", "accelerated", "warm-up review",
                                   "first twice", "patched first twice", "patched two seeds", "patched pair"):
            sys.exit(f"{r['instance_id']}: unknown evidence {r['evidence']!r}")
    return {r["instance_id"]: r for r in rows}


def table(api):
    mine = ours()
    verified = defaultdict(list)
    for e in api["entries"]:
        if e["live"]:
            verified[e["instance_id"]].append(e)
    out = []
    for t in api["targets"]:
        i = t["instance_id"]
        r = mine.pop(i, None)
        bv = t["best_variational"] or {}
        listed, lsig = bv.get("energy_per_site"), bv.get("sigma_per_site")
        official = [e for e in verified[i] if e["team"] == US]
        e, s = (num(r["energy"]), num(r["sigma"])) if r else (None, None)
        unreliable = r is not None and r["evidence"] == "sampling with unreliable sigma"
        if official:
            stage = "official"
            best = min(official, key=lambda x: x["energy_per_site"])
            if e is None or best["energy_per_site"] <= e or r["pr"] == "" or r["status"] != "entered":
                unreliable = False  # independent organizer measurement replaces the estimate
                e, s = best["energy_per_site"], best["sigma_per_site"]
        elif r and r["status"] == "entered":
            stage = "passed" if r["evidence"] in ("passed", "deterministic") else "entered"
        elif r:
            stage = "progress"
        else:
            stage = "untouched" if t["verifier"]["supported"] else "unscorable"
        gain = below = None
        ref, rsig = listed, lsig
        if official and listed == best["energy_per_site"]:   # the listed value is ours: compare with the one before it
            before = best.get("target_at_measurement") or {}
            ref, rsig = before.get("energy_per_site"), before.get("sigma_per_site")
        if e is not None and ref is not None and t["model"] != "Impurity":
            gain = 100 * (ref - e) / abs(ref)
            if not unreliable:
                below = ref - e > 2 * math.hypot(s or 0, rsig or 0)
        out.append(dict(
            instance_id=i, family=t["model"], stage=stage,
            verifier_can_score=t["verifier"]["supported"],
            listed_energy=listed, listed_sigma=lsig, our_energy=e, our_sigma=s,
            lower_by_percent=gain, lower_by_2_sigma=below,
            evidence=r["evidence"] if r else "", pr=r["pr"] if r else "", source=r["source"] if r else "",
            entry_by_others=";".join(sorted({x["team"] for x in verified[i] if x["team"] != US}))))
    if mine:
        print("Skipped, no longer an open problem:", ", ".join(sorted(mine)), file=sys.stderr)
    return out


GAS_2D = {13, 18, 19, 21, 25, 26, 29, 37, 42, 45, 50, 57, 58, 64, 69, 74, 90, 108, 113, 114, 120, 128}
GAS_3D = {14, 54, 64, 66, 102, 114, 162, 178, 226, 246}


def cells_named(text, dims):
    """Electron-gas cells named in a free-text description, as {(dimension, electrons)}."""
    found = set()
    dim = dims[0]
    # "rs 30-33" and the 30 in "74/30" are densities. "13+13" is one cell of 26.
    text = re.sub(r"\([^)]*\)", " ", text)
    text = re.sub(r"/?(?:square|sc|fcc|bcc)_(\d+)_P_[\d_.]+", r"; \1 e ", text)
    more = r"(?:\s*(?:,|-|–|→|/|and|or|to)\s*[\d.]+(?![\d.])(?!\s*(?:e\b|P\b|B\b|pol|bal|electrons)))*"
    text = re.sub(r"rs\s*=?\s*[\d.]+(?![\d.])" + more, " ", text)
    text = re.sub(r"/\s*[\d.]+(-[\d.]+)?", " ", text)
    text = re.sub(r"(\d+)\+(\d+)", lambda m: str(int(m[1]) + int(m[2])), text)
    for tok in re.finditer(r"2D|3D|BCC|cube|sc_?|\d+", text):
        w = tok[0]
        if w in ("2D", "3D"):
            dim = w
        elif w.isdigit():
            n = int(w)
            d = "3D" if n in (14, 54) else dim
            if n in (GAS_2D if d == "2D" else GAS_3D):
                found.add((d, n))
    return found


def ideas():
    """Every recorded experiment and log: (family, outcome, gas cells)."""
    out, folded = [], set()
    for line in (ROOT / "data/experiments.jsonl").read_text().splitlines():
        x = json.loads(line)
        out.append((x["area"], x["outcome"], x["system"]))
        folded.update(s["path"].split("/")[-1] for s in x["sources"] if s["path"].startswith("log/"))
    unread = []
    for f in sorted((ROOT / "log").glob("2*.md")):
        if f.name in folded:   # already a row of experiments.jsonl
            continue
        text = f.read_text()
        system, outcome = (re.search(rf"^{k}:\s*(.+)$", text, re.M) for k in ("system", "outcome"))
        if not (system and outcome):
            unread.append(f.name)
            continue
        s = system[1]
        area = ("Impurity" if s.startswith("Impurity") else
                "HEG2D+3D" if re.search(r"\b2D", s) and re.search(r"\b3D", s) else
                "HEG3D" if re.search(r"HEG3D|\b3D|BCC", s) else
                "HEG2D" if re.search(r"HEG|\b2D|electrons|balanced|\d+P\b|\d+ ?pol", s) and "Hubbard" not in s else
                "Hubbard" if "Hubbard" in s else "J1J2" if "J1-J2" in s else
                "Hchain" if re.search(r"hydrogen|H chain|Hchain", s) else "method")
        if "synthetic" in s or "toy" in s:
            area = "method"
        out.append((area, outcome[1].split()[0].strip(), s))
    if unread:
        print("Not counted, no system or outcome line:", ", ".join(unread), file=sys.stderr)
    return out


# ---------------------------------------------------------------- drawing

class Svg:
    def __init__(self, w, h, c, label):
        self.w, self.h, self.c, self.body, self.label = w, h, c, [], label

    def rect(self, x, y, w, h, fill, r=2):
        self.body.append(f'<rect x="{x:g}" y="{y:g}" width="{w:g}" height="{h:g}" rx="{r}" fill="{fill}"/>')

    def bar(self, x, y, w, h, fill, end):
        """A bar piece; only the last piece of a bar has rounded corners."""
        if not end or w < 4:
            return self.rect(x, y, w, h, fill, 0)
        self.body.append(f'<path d="M{x:g} {y:g}h{w - 4:g}a4 4 0 0 1 4 4v{h - 8:g}a4 4 0 0 1 -4 4h{4 - w:g}z" fill="{fill}"/>')

    def line(self, x1, y1, x2, y2, col):
        self.body.append(f'<path d="M{x1:g} {y1:g}L{x2:g} {y2:g}" stroke="{col}" stroke-width="1"/>')

    def dot(self, x, y, fill):
        self.body.append(f'<circle cx="{x:g}" cy="{y:g}" r="5" fill="{fill}" stroke="{self.c["bg"]}" stroke-width="1.5"/>')

    def text(self, x, y, s, size=13, col="ink", anchor="start", weight=400):
        self.body.append(f'<text x="{x:g}" y="{y:g}" font-size="{size}" fill="{self.c[col]}" '
                         f'text-anchor="{anchor}" font-weight="{weight}">{escape(str(s))}</text>')

    def save(self, path):
        path.write_text(
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {self.w} {self.h:g}" width="{self.w}" '
            f'height="{self.h:g}" role="img" aria-label="{escape(self.label)}" '
            f'font-family="system-ui,-apple-system,\'Segoe UI\',Helvetica,Arial,sans-serif">\n'
            f'<rect width="100%" height="100%" fill="{self.c["bg"]}"/>\n' + "\n".join(self.body) + "\n</svg>\n")


def draw_map(rows, c, path):
    left, step, cell, cols = 190, 11.5, 9.5, 60
    order = [k for k, _ in STAGES]
    by = defaultdict(list)
    for r in rows:
        by[r["family"]].append(order.index(r["stage"]))
    count = Counter(r["stage"] for r in rows)
    s = Svg(900, 0, c, f"One square for each of {len(rows):,} open problems, colored by how far our work has got")
    s.text(16, 28, f"All {len(rows):,} open problems, by how far our work has got", 17, weight=600)
    s.text(16, 48, "One square is one problem", 13, "ink2")
    for n, (k, name) in enumerate(STAGES):
        x, y = 16 + 296 * (n % 3), 76 + 22 * (n // 3)
        s.rect(x, y - 10, 11, 11, c[k])
        s.text(x + 18, y, f"{name}: {count[k]:,}", 13)
    y = 134
    for group, fams in GROUPS:
        s.text(16, y, group, 13, "ink2", weight=600)
        y += 10
        for k, name in fams:
            cells = sorted(by.pop(k, []))
            if not cells:
                continue
            s.text(16, y + 9, name, 13)
            s.text(left - 14, y + 9, len(cells), 13, "ink2", "end")
            for n, st in enumerate(cells):
                s.rect(left + step * (n % cols), y + step * (n // cols), cell, cell, c[order[st]], 1.5)
            y += step * math.ceil(len(cells) / cols) + 8
        y += 18
    if by:
        sys.exit(f"New problem family, add it to GROUPS: {sorted(by)}")
    s.h = y - 8
    s.save(path)


def draw_gains(rows, c, path):
    pts = defaultdict(list)
    for r in rows:
        if r["lower_by_2_sigma"]:
            pts[r["family"]].append((r["lower_by_percent"], r["stage"]))
    lo = math.floor(math.log10(min(g for v in pts.values() for g, _ in v)))
    hi = math.ceil(math.log10(max(g for v in pts.values() for g, _ in v)))
    left, right = 190, 870
    X = lambda g: left + (right - left) * (math.log10(g) - lo) / (hi - lo)
    s = Svg(900, 0, c, "How far each of our energies lies below the listed value, in percent, by family")
    s.text(16, 28, "How far our energies lie below the listed value", 17, weight=600)
    s.text(16, 48, "One dot is one problem. Percent of the listed energy, each step on the axis is 10 times more", 13, "ink2")
    used = [k for k, _ in STAGES if any(st == k for v in pts.values() for _, st in v)]
    x = 16
    for k in used:
        name = dict(STAGES)[k]
        s.dot(x + 5, 72, c[k])
        s.text(x + 16, 76, name, 13)
        x += 40 + 7.2 * len(name)
    lanes, y = [], 100
    for fam in sorted(pts, key=lambda k: -len(pts[k])):
        placed = []
        for g, st in sorted(pts[fam]):
            px, k = X(g), 0
            while True:   # nearest free slot above or below the middle
                dy = (k + 1) // 2 * 8 * (1 if k % 2 else -1)
                if all((px - a) ** 2 + (dy - b) ** 2 >= 81 for a, b, _ in placed):
                    break
                k += 1
            placed.append((px, dy, st))
        half = max(abs(b) for _, b, _ in placed) + 12
        lanes.append((fam, y + half, placed))
        y += 2 * half + 4
    for e in range(lo, hi + 1):
        s.line(X(10 ** e), 96, X(10 ** e), y, c["grid"])
        s.text(X(10 ** e), y + 18, f"{10.0 ** e:.10f}".rstrip("0").rstrip(".") + "%", 12, "ink2", "middle")
    for fam, mid, placed in lanes:
        s.text(16, mid + 4, NAMES[fam], 13)
        s.text(left - 14, mid + 4, len(placed), 13, "ink2", "end")
        for px, dy, st in placed:
            s.dot(px, mid + dy, c[st])
    s.h = y + 34
    s.save(path)


def draw_ideas(tried, c, path, top=14):
    n = defaultdict(Counter)
    for area, outcome, system in tried:
        if area.startswith("HEG") or area in ("method", "infrastructure"):
            for cell in cells_named(system, ["3D" if area == "HEG3D" else "2D"]):
                n[cell][outcome] += 1
    cells = sorted(n, key=lambda k: -sum(n[k].values()))[:top]
    parts = [("helped", "Helped", ("helped",)), ("unclear", "Mixed or unclear", ("mixed", "inconclusive")),
             ("unresolved", "No usable result", ("unresolved",)), ("failed", "Failed", ("failed",))]
    most = sum(n[cells[0]].values())
    tick = next(t for t in (5, 10, 20, 25, 50, 100, 200) if most / t <= 6)
    left, right = 190, 850
    X = lambda v: left + (right - left) * v / (tick * math.ceil(most / tick))
    s = Svg(900, 0, c, "Recorded experiments on the electron gas by cell size and outcome")
    s.text(16, 28, "Where the electron-gas ideas were tried", 17, weight=600)
    s.text(16, 48, f"Recorded experiments that name a cell size, for the {len(cells)} most used sizes. "
                   "One experiment can count at several sizes", 13, "ink2")
    x = 16
    for k, name, _ in parts:
        s.rect(x, 66, 11, 11, c[k])
        s.text(x + 18, 76, name, 13)
        x += 46 + 7.2 * len(name)
    y0, y = 94, 100
    bottom = y + 24 * len(cells)
    for v in range(0, tick * math.ceil(most / tick) + 1, tick):
        s.line(X(v), y0, X(v), bottom, c["axis"] if v == 0 else c["grid"])
        s.text(X(v), bottom + 18, v, 12, "ink2", "middle")
    for d, e in cells:
        s.text(16, y + 13, f"{e} electrons, {d}", 13)
        vals = [(k, sum(n[(d, e)][o] for o in os)) for k, _, os in parts]
        vals = [(k, v) for k, v in vals if v]
        at = 0
        for j, (k, v) in enumerate(vals):
            end = j == len(vals) - 1
            s.bar(X(at), y + 1, X(at + v) - X(at) - (0 if end else 2), 16, c[k], end)
            at += v
        s.text(X(at) + 7, y + 13, at, 13)
        y += 24
    s.h = bottom + 34
    s.save(path)
    return n


# ---------------------------------------------------------------- README

def picture(name, alt):
    return (f'<picture>\n  <source media="(prefers-color-scheme: dark)" srcset="figures/progress-{name}-dark.svg">\n'
            f'  <img src="figures/progress-{name}-light.svg" width="900" alt="{escape(alt)}">\n</picture>')


def section(rows, tried, cells, date):
    c = Counter(r["stage"] for r in rows)
    entered = c["official"] + c["passed"] + c["entered"]
    scorable = sum(r["verifier_can_score"] for r in rows)
    gas = sum(r["family"].startswith("HEG") for r in rows if r["stage"] in ("official", "passed", "entered"))
    named = sum(1 for a, _, s in tried if cells_named(s, ["3D" if a == "HEG3D" else "2D"])
                and (a.startswith("HEG") or a in ("method", "infrastructure")))
    top = max(cells, key=lambda k: sum(cells[k].values()))
    area = Counter()
    for a, _, _ in tried:
        for k in (("HEG2D", "HEG3D") if a == "HEG2D+3D" else (a,)):
            area[k] += 1
    L = ["## How far along is every open problem", "",
         f"The leaderboard has {len(rows):,} open problems, and its verifier can score {scorable:,} of them. "
         f"We have entries on **{entered}** and have started **{c['progress']}** more. "
         "The live QMBL data used here lists no published measurements for this team. "
         "Check the [audit](audit/followup/README.md) for pending results." if not c["official"] else
         f"The leaderboard has {len(rows):,} open problems, and its verifier can score {scorable:,} of them. "
         f"We have entries on **{entered}**, of which **{c['official']}** are officially measured, "
         f"and have started **{c['progress']}** more.", "",
         picture("map", f"One square per open problem. {entered} have an entry from us, {c['progress']} are started."), "",
         f"- **{gas} of the {entered} entries are electron-gas cells.** Molecules, atoms and quantum dots are mostly "
         "outside what the verifier can score today.",
         "- **\"Passed our verifier runs\"** counts local full-budget pairs with the unchanged scorer and deterministic results. "
         "The [protocol audit](audit/budget/README.md) separates repeated samplers, modified code and partial runs. "
         "The map classifies the quoted estimate, even when a separate cross-check exists.",
         "- **\"Started\"** means an open claim, or a state of ours that isn't entered.", "",
         picture("gains", "How far our energies lie below the listed value, by family, on a logarithmic percent scale"), "",
         "A large gain can mean an old or weak listed value as much as a good state of ours. "
         "The graph omits entries with unreliable uncertainties, entries without a target, gains of at most two standard errors, "
         "and impurity models, which require full-precision total energies for these comparisons.", "",
         picture("ideas", "Recorded experiments on the electron gas by number of electrons, split by outcome"), "",
         f"{len(tried)} experiments are recorded, and {named} name an electron-gas cell size. "
         f"{sum(cells[top].values())} of those are on the {top[1]}-electron {top[0]} cell. "
         "Sizes are read from free text by a script, so treat the counts as approximate.", "",
         "<details>", "<summary><b>The same numbers as a table</b></summary>", "",
         "| Family | Open | Verifier can score | Started | Entered | of these, passed our runs | Officially measured | "
         "Entries by other teams | Median gain | Experiments |",
         "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for _, fams in GROUPS:
        for k, name in fams:
            f = [r for r in rows if r["family"] == k]
            if not f:
                continue
            s = Counter(r["stage"] for r in f)
            g = [r["lower_by_percent"] for r in f if r["lower_by_2_sigma"]]
            cols = [len(f), sum(r["verifier_can_score"] for r in f), s["progress"],
                    s["official"] + s["passed"] + s["entered"], s["passed"], s["official"],
                    sum(bool(r["entry_by_others"]) for r in f), f"{median(g):.2g}%" if g else 0, area[k]]
            L.append(f"| {name} | " + " | ".join(str(x) if x else "" for x in cols) + " |")
    L += ["", "\"Entries by other teams\" counts problems where another team has an officially measured entry. "
          "An experiment on both the 2D and the 3D gas counts in both rows; "
          f"{area['method'] + area['infrastructure']} on methods and tools are in none.", "", "</details>", "",
          f"Every problem is a row in [data/progress.csv](data/progress.csv). Leaderboard data of {date}. "
          "To update: edit your row in [data/our-results.csv](data/our-results.csv), then run "
          "`python3 library/progress.py`."]
    return "\n".join(L)


def main():
    api = load_api(sys.argv[1] if len(sys.argv) > 1 else None)
    rows, tried = table(api), ideas()
    with open(ROOT / "data/progress.csv", "w", newline="") as f:
        w = csv.DictWriter(f, rows[0], lineterminator="\n")
        w.writeheader()
        for r in rows:
            r = dict(r)
            if r["lower_by_percent"] is not None:
                r["lower_by_percent"] = f"{r['lower_by_percent']:.4g}"
            w.writerow(r)
    figs = ROOT / "figures"
    figs.mkdir(exist_ok=True)
    for mode, c in (("light", LIGHT), ("dark", DARK)):
        draw_map(rows, c, figs / f"progress-map-{mode}.svg")
        draw_gains(rows, c, figs / f"progress-gains-{mode}.svg")
        cells = draw_ideas(tried, c, figs / f"progress-ideas-{mode}.svg")
    readme = ROOT / "README.md"
    text = readme.read_text()
    a, b = "<!-- BEGIN PROGRESS (made by library/progress.py, don't edit) -->", "<!-- END PROGRESS -->"
    if text.count(a) != 1 or text.count(b) != 1:
        sys.exit("README.md needs one pair of PROGRESS markers")
    head, tail = text.split(a)[0], text.split(b)[1]
    readme.write_text(f"{head}{a}\n\n{section(rows, tried, cells, api['built'])}\n\n{b}{tail}")
    print(Counter(r["stage"] for r in rows))


if __name__ == "__main__":
    main()
