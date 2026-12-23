#!/usr/bin/env python3
"""Rewrite LEADERBOARD.md: who holds the best values on the official open problems, with paper and code.

  git clone --depth 1 https://github.com/quantum-many-body-leaderboard/open-problems /tmp/open
  python3 library/leaderboard.py /tmp/open/README.md <commit of that clone> <date>

Reads only the tables in that README. Standard library only.
"""
import re, sys
from collections import OrderedDict
from pathlib import Path

LIB = Path(__file__).resolve().parent


def pages():
    """DOI or arXiv number -> our page about that paper."""
    out = {}
    for f in (LIB / "papers").glob("*.md"):
        head = f.read_text().split("\n---\n")[0].lower()
        if f.name.startswith("_"):
            continue
        for ref in re.findall(r"10\.\d{4,}/[^\s),;]+|\d{4}\.\d{4,5}", head):
            out[ref] = f.name
    return out


def main(readme, commit, date):
    fam, inst, data = None, None, OrderedDict()
    cells = {}
    for line in Path(readme).read_text().splitlines():
        m = re.match(r"<summary><b>(.+?)</b>: (\d+) instances", line)
        if m:
            fam = m[1]
            data[fam], cells[fam], inst = OrderedDict(), int(m[2]), None
        if not fam or not line.startswith("| ") or line.startswith(("| instance", "|---")):
            continue
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        if len(c) < 5 or not c[1].startswith("best"):
            continue
        ref = re.search(r"\[([^\]]+)\]\((https://doi\.org/[^)\s]+)\)", c[3])
        method = re.sub(r"\s*\[.*|\s*patunz….*", "", c[3]).strip()
        code = re.search(r"\((https?://[^)\s]+)\)", c[4])
        label = re.search(r"\[([^\]]+)\]", c[4])
        if ref:
            key = (ref[1], ref[2])
        elif re.search(r"\S+(…|\.\.\.)$|\w+ \(\d{4}\)$", c[3]):
            who = re.search(r"(\S+)(?:…|\.\.\.)$|(\w+ \(\d{4}\))$", c[3])
            method = c[3][:who.start()].strip()
            key = ((who[1] or who[2]) + ", accepted entry", "")
        else:
            key = (re.sub(r"<[^>]+>", "", c[3])[:60] or "not named", "")
        e = data[fam].setdefault(key, dict(kind={}, method=[], code=OrderedDict()))
        k = c[1].replace("best ", "")
        e["kind"][k] = e["kind"].get(k, 0) + 1
        if method and method not in e["method"]:
            e["method"].append(method)
        if code:
            url = code[1]
            name = "run scripts" if label[1] == "run script" else label[1]
            if label[1] == "run script":
                url = re.sub(r"/blob/([^/]+)/(scripts|programs)/([^/]+)/.*", r"/tree/\1/\2/\3", url)
            uses = "uses " if "*uses" in c[4] else ""
            e["code"].setdefault(uses + f"[{name}]({url})", 1)
    have = pages()
    o = ["# Who holds the best values, with paper and code", "",
         f"Made by `python3 library/leaderboard.py` from the official list of open problems at commit `{commit[:7]}` ({date}). "
         "Don't edit it by hand.", "",
         "Each number counts the open cells where that paper has the best value of its kind. **Variational** values are the ones an "
         "entry has to beat. Projected, extrapolated and approximate values can lie below the true energy. "
         "\"uses\" means that the paper names the library, not that its own scripts are public. An empty code column means "
         "the leaderboard links none.", "",
         "A paper without a page of ours hasn't been read by us. Check the licence in a code's repository before you reuse it. "
         "The ones we checked are in [code/](code/).", ""]
    total = papers = coded = 0
    seen = set()
    for fam, refs in data.items():
        o += [f"## {fam}", "", f"{cells[fam]} open cells.", "",
              "| Paper | Variational | Projected | Other | Method | Code |", "|---|---:|---:|---:|---|---|"]
        for (name, url), e in sorted(refs.items(), key=lambda t: (-t[1]["kind"].get("variational", 0), -sum(t[1]["kind"].values()))):
            k = e["kind"]
            other = sum(v for x, v in k.items() if x not in ("variational", "projected"))
            ref = url.lower().replace("https://doi.org/", "")
            ax = re.search(r"arxiv\.(\d{4}\.\d{4,5})", ref)
            page = have.get(ref) or (ax and have.get(ax[1])) or ("patunz-2026.md" if name.startswith("patunz") and "gas" in fam else
                                                               "patunz-2026-j1j2.md" if name.startswith("patunz") else None)
            cell = f"[{name}]({url})" if url else name
            if page and (LIB / "papers" / page).exists():
                cell += f", [our page](papers/{page})"
            meth = ", ".join(e["method"][:3]) + (" and others" if len(e["method"]) > 3 else "")
            codes = list(e["code"])
            code = ", ".join(codes[:2]) + (f" and {len(codes) - 2} more" if len(codes) > 2 else "")
            o.append(f'| {cell} | {k.get("variational", "")} | {k.get("projected", "")} | {other or ""} | {meth} | {code} |')
            if (name, url) not in seen:
                papers += 1
                coded += bool(codes)
            seen.add((name, url))
        o.append("")
    o.insert(8, f"{papers} papers and entries over {sum(cells.values())} open cells. {coded} of them have a code link or name a library.")
    o.insert(9, "")
    (LIB / "LEADERBOARD.md").write_text("\n".join(o))
    print(papers, coded)


main(*sys.argv[1:4])
