#!/usr/bin/env python3
"""Search, check and list the library. Standard library only.

  python3 library/lib.py find WORD...            entries that contain every word
  python3 library/lib.py find --kind formula W   only papers, formulas, code or ideas
  python3 library/lib.py find --to Hubbard W     ideas and formulas that could carry over to a model
  python3 library/lib.py check                   missing fields, dead links between entries, unknown IDs
  python3 library/lib.py index                   rewrite INDEX.md
"""
import json, re, sys
from pathlib import Path

LIB = Path(__file__).resolve().parent
ROOT = LIB.parent
NEED = {
    "papers": "title authors year link code models systems energy_kind comparable read added",
    "formulas": "title origin models status checked_how added",
    "code": "title kind origin link licence models tests added",
    "ideas": "title state models experiments added",
}
ALLOWED = {
    ("papers", "energy_kind"): {"variational", "projected", "extrapolated", "exact", "none"},
    ("papers", "read"): {"full", "part", "abstract", "not opened"},
    ("formulas", "origin"): {"paper", "ours", "standard"},
    ("formulas", "status"): {"checked", "derived", "mismatch", "unchecked"},
    ("code", "origin"): {"ours", "other"},
    ("ideas", "carry_tried"): {"yes", "partly", "no"},
    ("formulas", "carry_tried"): {"yes", "partly", "no"},
    ("ideas", "state"): {"works", "mixed", "failed", "overtaken", "open"},
}
PAGES = {"E": "EXPERIMENTS.md", "F": "FAILED.md", "V": "OVERTAKEN.md",
         "Q": "BACKLOG.md", "C": "BACKLOG.md", "O": "BACKLOG.md", "N": "BACKLOG.md"}


def split(value):
    return [v.strip() for v in value.split(",") if v.strip()]


def load():
    out = []
    for kind in NEED:
        for path in sorted((LIB / kind).glob("*.md")):
            if path.name.startswith("_"):
                continue
            text = path.read_text()
            m = re.match(r"---\n(.*?)\n---\n(.*)", text, re.S)
            meta, body = {}, text
            if m:
                body = m[2]
                for line in m[1].splitlines():
                    if ":" in line and not line.startswith(" "):
                        k, v = line.split(":", 1)
                        meta[k.strip()] = re.sub(r"\s{2,}#.*$", "", v).strip()
            out.append(dict(kind=kind, id=path.stem, path=path, meta=meta, body=body, text=text))
    return out


def known_ids():
    ids = set()
    for page in set(PAGES.values()):
        f = ROOT / page
        if f.exists():
            ids |= set(re.findall(r"\b[EFVQCON]-\d+\b", f.read_text()))
    return ids


def check(entries):
    seen = {}
    names = {k: {e["id"] for e in entries if e["kind"] == k} for k in NEED}
    ids, bad = known_ids(), []
    for e in entries:
        where, m = f'{e["kind"]}/{e["id"]}.md', e["meta"]
        if not m:
            bad.append(f"{where}: no header block between --- lines")
            continue
        for f in NEED[e["kind"]].split():
            if not m.get(f):
                bad.append(f"{where}: '{f}' is empty")
        for (kind, f), ok in ALLOWED.items():
            if kind == e["kind"]:
                for v in split(m.get(f, "")):
                    if v not in ok:
                        bad.append(f"{where}: {f} is '{v}', use one of {', '.join(sorted(ok))}")
        for f, kind in (("source", "papers"), ("code", "code"), ("formulas", "formulas"), ("papers", "papers")):
            if e["kind"] == "papers" and f == "code":
                continue
            for v in split(m.get(f, "")):
                if v not in names[kind]:
                    bad.append(f"{where}: {f} names '{v}', and there is no {kind}/{v}.md")
        for i in split(m.get("experiments", "")):
            if i not in ids:
                bad.append(f"{where}: unknown experiment '{i}'")
        for target in re.findall(r"\]\(([^)#\s]+)", e["body"]):
            if "://" not in target and not (e["path"].parent / target).exists():
                bad.append(f"{where}: dead link {target}")
        if e["kind"] == "papers":
            for ref in re.findall(r"(?:10\.\d{4,}/[^\s),]+|\d{4}\.\d{4,5})", m.get("link", "").lower()):
                if seen.setdefault(ref, where) != where:
                    bad.append(f"{where}: same paper as {seen[ref]}")
        for link in re.findall(r"https://github\.com/jjoshua2/[^\s)]+/(?:blob|tree)/([^/\s)]+)", e["text"]):
            if not re.fullmatch(r"[0-9a-f]{7,40}", link):
                bad.append(f"{where}: code link uses '{link}', pin it to a commit")
    return bad


def cell(s):
    return s.replace("|", "\\|")


def index(entries):
    n = {k: [e for e in entries if e["kind"] == k] for k in NEED}
    used = {}
    for e in entries:
        for f in ("source", "code", "formulas", "papers"):
            for v in split(e["meta"].get(f, "")):
                used.setdefault(v, []).append(e)
    link = lambda e: f'[{cell(e["meta"].get("title") or e["id"])}]({e["kind"]}/{e["id"]}.md)'
    exp = lambda e: ", ".join(split(e["meta"].get("experiments", ""))[:6]) + (
        " …" if len(split(e["meta"].get("experiments", ""))) > 6 else "")
    g = lambda e, f: cell(e["meta"].get(f, ""))
    o = ["# Library index", "",
         "Made by `python3 library/lib.py index`. Don't edit it by hand: edit the entry and run the command again.", "",
         "How to add an entry: [README.md](README.md).", "",
         f'{len(n["papers"])} papers and other teams\' entries, {len(n["formulas"])} formulas, '
         f'{len(n["code"])} pieces of code, {len(n["ideas"])} ideas.', ""]
    odd = [e for e in n["formulas"] if e["meta"].get("status") == "mismatch"]
    if odd:
        o += ["## Formulas that disagree with their paper or code", ""]
        o += [f'- {link(e)}: {g(e, "checked_how")}' for e in odd] + [""]
    o += ["## Formulas", "", "| Formula | From | Status | Models | Experiments |", "|---|---|---|---|---|"]
    o += [f'| {link(e)} | {g(e, "origin")} | {g(e, "status")} | {g(e, "models")} | {exp(e)} |' for e in n["formulas"]]
    o += ["", "## Our ideas", "", "| Idea | State | Models | Experiments |", "|---|---|---|---|"]
    o += [f'| {link(e)} | {g(e, "state")} | {g(e, "models")} | {exp(e)} |' for e in n["ideas"]]
    targets = {}
    for e in n["ideas"]:
        for v in split(e["meta"].get("carries_to", "")):
            targets.setdefault(v, []).append(e)
    o += ["", "## Ideas that could carry over to another problem", "",
          "Our inference unless marked. Each idea page says what would have to change.", ""]
    for v, es in sorted(targets.items(), key=lambda t: (-len(t[1]), t[0])):
        order = {"works": 0, "mixed": 1, "open": 2, "overtaken": 3, "failed": 4}
        es = sorted(es, key=lambda e: order.get(e["meta"].get("state"), 5))
        o += [f"**To {v}:**", ""]
        o += [f'- {link(e)} ({g(e, "state")} on {g(e, "models")}'
              + ("" if e["meta"].get("carry_tried") == "no" else f'; carried over: {g(e, "carry_tried")}') + ")" for e in es] + [""]
    o += ["", "## Code", "", "| Code | Kind | From | Licence | Models |", "|---|---|---|---|---|"]
    o += [f'| {link(e)} | {g(e, "kind")} | {g(e, "author") or g(e, "origin")} | {g(e, "licence")} | {g(e, "models")} |' for e in n["code"]]
    o += ["", "## Papers and other teams' entries", "",
          "| Paper | Year | Models | Energies | Compares with ours | Opened |", "|---|---|---|---|---|---|"]
    o += [f'| {link(e)} | {g(e, "year")} | {g(e, "models")} | {g(e, "energy_kind")} | {g(e, "comparable")} | {g(e, "read")} |'
          for e in sorted(n["papers"], key=lambda e: (e["meta"].get("models", ""), e["id"]))]
    (LIB / "INDEX.md").write_text("\n".join(o) + "\n")


def main(a):
    if not a or a[0] not in ("find", "check", "index"):
        return print(__doc__)
    entries = load()
    if a[0] == "check":
        bad = check(entries)
        print("\n".join(bad) or f"{len(entries)} entries, no problems")
        return 1 if bad else 0
    if a[0] == "index":
        index(entries)
        return print(f"INDEX.md lists {len(entries)} entries")
    words, kind, to = a[1:], None, None
    if "--kind" in words:
        i = words.index("--kind")
        kind = words[i + 1].rstrip("s")
        del words[i:i + 2]
    if "--to" in words:
        i = words.index("--to")
        to = words[i + 1].lower()
        del words[i:i + 2]
    for e in entries:
        if to and to not in [v.lower() for v in split(e["meta"].get("carries_to", ""))]:
            continue
        if kind and e["kind"].rstrip("s") != kind:
            continue
        if all(w.lower() in (e["id"] + e["text"]).lower() for w in words):
            m = e["meta"]
            tag = m.get("status") or m.get("state") or m.get("kind") or m.get("energy_kind", "")
            carry = f'  (tried there: {m.get("carry_tried")})' if to else ""
            print(f'{e["path"].relative_to(ROOT)}  [{tag}]  {m.get("title", "")}{carry}')


if __name__ == "__main__":
    try:
        import signal
        signal.signal(signal.SIGPIPE, signal.SIG_DFL)
    except (ImportError, AttributeError):
        pass
    sys.exit(main(sys.argv[1:]))
