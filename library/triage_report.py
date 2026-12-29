"""Export a standalone, searchable review. Generated HTML belongs outside the index."""
import argparse
import datetime
import json
from pathlib import Path
import re
import subprocess

import triage as t


def article(path, text, commit, status):
    h = t.header(text)
    body = re.sub(r"\A---\n.*?\n---\n", "", text, count=1, flags=re.S).strip()
    body = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", body).replace("**", "")
    return dict(id=h.get("item") or Path(path).stem, area=h.get("agent", "Log"),
                system=h.get("system") or h.get("claimed", ""), idea=body.split("\n")[0].lstrip("# "),
                result=body, outcome=status, evidence=h.get("evidence"), retry=h.get("retry"),
                sources=[dict(path=path, commit=commit)])


def render(root=t.ROOT):
    rows, logs = t.load(root)
    t.validate(rows, logs)
    summary = t.audit(rows, logs)
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()
    labels = t.log_labels(logs)
    claims = []
    for path, text in t.documents(root, "claims"):
        state = t.first(t.header(text).get("status", ""))
        if state in {"open", "active", "claimed"}:
            claims.append(article(path, text, head, state))
    unlinked = [article(p, logs[p], head, labels[p]) for p in summary["logs outside summaries"]]
    for row in rows.values():
        row["warning"] = t.pair_warning(row)
        for s in row["sources"]:
            s["header"] = labels.get(s["path"])
    data = dict(rows=list(rows.values()), claims=claims, logs=unlinked, head=head,
                date=datetime.date.today().isoformat())
    template = (root / "library/triage_report.html").read_text(encoding="utf-8")
    # Text inside a script element must not be able to close its enclosing tag.
    return template.replace("__INDEX_JSON__", json.dumps(data, ensure_ascii=False).replace("<", r"\u003c"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    html = render()
    with args.output.open("x", encoding="utf-8") as file:
        file.write(html)
