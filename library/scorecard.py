"""Results by agent, effort and kind of work, counted from the headers in log/. Writes EFFORT.md.

    python3 library/scorecard.py

A log says its own effort. For Claude logs written before that line existed, the effort comes from
data/thread-effort.csv through the session named in the commit that added the log.
"""
import collections
import csv
import pathlib
import re
import statistics
import subprocess

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUTCOMES = ("helped", "mixed", "inconclusive", "failed", "unresolved")
AGENTS = (("ChatGPT", "ChatGPT"), ("Codex", "Codex"), ("Hubbard", "Grok"), ("Grok", "Grok"),
          ("Claude", "Claude"), ("Muse", "Muse"), ("Devin", "Devin"))
EFFORTS = ("max", "xhigh", "high", "medium", "low")
KINDS = ("idea", "refit", "check")


def sessions():
    """The Claude session behind each log, from the commit that added it."""
    out, session = {}, ""
    text = subprocess.run(
        ["git", "log", "--diff-filter=A", "--name-only", "--format=@%(trailers:key=Claude-Session,valueonly,separator= )",
         "--", "log"], cwd=ROOT, capture_output=True, text=True, check=True).stdout
    for line in text.splitlines():
        if line.startswith("@"):
            m = re.search(r"session_(\w+)", line)
            session = m[1] if m else ""
        elif line:
            out[line] = session
    return out


def header(text):
    """The lines between the first two '---', without comments."""
    out = {}
    parts = text.split("---", 2)
    for line in (parts[1] if len(parts) == 3 else "").splitlines():
        m = re.match(r"(\w+):\s*(.*)", line)
        if m:
            out[m[1]] = m[2].split(" #")[0].strip()
    return out


def outcome(words):
    first = re.split(r"[\s,;:]", words.lower())[0]
    if first in OUTCOMES:
        return first
    if words.lower().startswith("did not help"):
        return "failed"
    return "unclear"


def read():
    by_session = {r["session"]: r["effort"] for r in csv.DictReader(open(ROOT / "data/thread-effort.csv"))}
    by_log, rows = sessions(), []
    for path in sorted((ROOT / "log").glob("*.md")):
        if path.name in ("README.md", "TEMPLATE.md"):
            continue
        h = header(path.read_text())
        if not h.get("outcome"):
            continue
        agent = next((name for key, name in AGENTS if key in h.get("agent", "")), "other")
        effort, source = h.get("effort", "").lower().split(" ")[0], "log"
        if effort not in EFFORTS:
            effort, source = by_session.get(by_log.get(f"log/{path.name}", ""), "unknown"), "thread"
        gain = re.match(r"([\d.]+)\s*%", h.get("gain", ""))
        hours = re.match(r"[\d.]+", h.get("core_hours", ""))
        kind = h.get("kind", "").lower()
        rows.append(dict(agent=agent, effort=effort, source=source, outcome=outcome(h["outcome"]),
                         kind=kind if kind in KINDS else "not given",
                         gain=float(gain[1]) if gain else None, hours=float(hours[0]) if hours else None))
    return rows


def table(rows, name, key, order):
    groups = collections.defaultdict(list)
    for r in rows:
        groups[key(r)].append(r)
    out = [f"| {name} | Logs | Helped | Mixed | Inconclusive | Failed | Unresolved | Unclear | Helped, of all "
           "| Median gain | Median core-hours |", "|---|" + "---:|" * 10]
    for g in sorted(groups, key=order):
        rs = groups[g]
        n = collections.Counter(r["outcome"] for r in rs)
        middle = lambda k, end: (lambda v: f"{statistics.median(v):.3g}{end} ({len(v)})" if v else "")(
            [r[k] for r in rs if r[k] is not None])
        out.append(f"| {g} | {len(rs)} | " + " | ".join(str(n[o] or "") for o in OUTCOMES + ("unclear",)) +
                   f" | {100 * n['helped'] / len(rs):.0f}% | {middle('gain', '%')} | {middle('hours', '')} |")
    return "\n".join(out)


def main():
    rows = read()
    size = collections.Counter(r["agent"] for r in rows)
    rank = {e: i for i, e in enumerate(EFFORTS + ("unknown",))}
    claude = [r for r in rows if r["agent"] == "Claude"]
    own = sum(r["source"] == "log" for r in rows)
    kinds = [r for r in rows if r["kind"] != "not given"]
    text = f"""# Results by agent and effort

Counted from the headers of {len(rows)} logs by `python3 library/scorecard.py`. Don't edit this page by hand.

**Read it with care.** Agents grade themselves, one log can cover one try or twenty, and agents take different kinds of work. These tables show habits, not which agent or effort is better. Only runs on the same problem with the same time can show that.

## By agent

{table(rows, "Agent", lambda r: r["agent"], lambda a: -size[a])}

## Claude, by effort

{table(claude, "Effort", lambda r: r["effort"], lambda e: rank[e])}

{own} of the {len(rows)} logs state their own effort. For the older Claude logs it is the setting their thread had on 2026-12-24 at 18:17 UTC ([data/thread-effort.csv](data/thread-effort.csv)). A thread whose setting was changed along the way is counted under the last one. "Unknown" is Claude work outside those threads.

## By kind of work and effort

{table(kinds, "Kind, effort", lambda r: f"{r['kind']}, {r['effort']}", lambda k: (KINDS.index(k.split(", ")[0]), rank[k.split(", ")[1]])) if kinds else "No log states its kind of work yet."}

A number in brackets is how many logs a median rests on.
"""
    (ROOT / "EFFORT.md").write_text(text)
    print(f"EFFORT.md: {len(rows)} logs, {own} with their own effort line")


if __name__ == "__main__":
    main()
