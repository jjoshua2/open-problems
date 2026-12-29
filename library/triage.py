#!/usr/bin/env python3
"""Find prior work before claiming a task. Read-only, offline, standard library.

    python3 library/triage.py --brief
    python3 library/triage.py --check-claim claims/MY-ITEM.md
    python3 library/triage.py F-223
    python3 library/triage.py Hubbard 6x32
    python3 library/triage.py --audit
    python3 library/triage.py --check log/MY-LOG.md
"""
import argparse
from collections import Counter, defaultdict
from datetime import date, datetime
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from textwrap import shorten

ROOT = Path(__file__).resolve().parents[1]
OUTCOMES = {"helped", "mixed", "failed", "inconclusive", "unresolved"}
ACTIONS = {"repair", "retest", "redirect", "split", "park"}
UNCERTAIN = {"inconclusive", "unresolved"}


def brief(root=ROOT):
    """Report this checkout. start.sh handles the network refresh separately."""
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()
    subprocess.run(["git", "diff", "--quiet", revision, "--", "AGENTS.md", "verify.py",
                    "verifier", "claims/TEMPLATE.md", "log/TEMPLATE.md", "library/triage.py"],
                   cwd=root, check=True)
    pins = subprocess.check_output([sys.executable, "-B", "verify.py", "--pins"], cwd=root, text=True)
    return {"index_commit": revision, "pins": dict(line.split() for line in pins.splitlines()),
            "instructions": (root / "AGENTS.md").read_text(encoding="utf-8")}


def header(text):
    """Read the flat fields used by the templates. Never infer a verdict from prose."""
    block = re.match(r"\A---[ \t]*\n(.*?)^---[ \t]*$", text, re.M | re.S)
    return {k.lower(): re.split(r"\s+#\s", v, maxsplit=1)[0].strip()
            for k, v in re.findall(r"^(\w+):([^\n]*)", block[1], re.M)} if block else {}


def first(value):
    return re.split(r"[\s,:;]", value.lower())[0] or "unknown"


def documents(root, folder):
    for p in sorted((root / folder).glob("*.md")):
        if p.name not in ("README.md", "TEMPLATE.md", "_TEMPLATE.md"):
            yield p.relative_to(root).as_posix(), p.read_text(encoding="utf-8")


def load(root=ROOT):
    rows = {}
    for line in (root / "data/experiments.jsonl").read_text(encoding="utf-8").splitlines():
        row = json.loads(line)
        if row["id"] in rows:
            raise ValueError(f"Duplicate experiment {row['id']}")
        rows[row["id"]] = row
    logs = dict(documents(root, "log"))
    annotate_sources(root, rows, logs)
    return rows, logs


def reviewed_sources(manifest):
    """Replay dated reviews without erasing the original audit or silently skipping edits."""
    with manifest.open(encoding="utf-8", newline="") as file:
        items = {item["path"]: item for item in csv.DictReader(file)}
    updates = manifest.with_name("reviews.csv")
    if updates.exists():
        with updates.open(encoding="utf-8", newline="") as file:
            for update in csv.DictReader(file):
                path = update["path"]
                item = items.get(path)
                if not item or item["reviewed_blob"] != update["previous_blob"]:
                    raise ValueError(f"{path}: review does not extend the previous snapshot")
                if (not all(re.fullmatch("[0-9a-f]{40}", update[key] or "")
                            for key in ("revision", "reviewed_blob"))
                        or update["reviewed_blob"] == update["previous_blob"]
                        or not (update["note"] or "").strip()):
                    raise ValueError(f"{path}: check the review revision, blob and note")
                item.update(reviewed_blob=update["reviewed_blob"], revision=update["revision"],
                            review_note=update["note"])
    return items.values()


def annotate_sources(root, rows, logs):
    """Compare reviewed local text with the dated evidence snapshot, offline."""
    manifest = root / "audit/budget/sources.csv"
    if not manifest.exists():
        return
    for item in reviewed_sources(manifest):
        path = item["path"]
        raw = logs.get(path, "").encode("utf-8")
        # Git blob IDs here are change detectors, never an authenticity check.
        blob = hashlib.sha1(b"blob %d\0" % len(raw) + raw, usedforsecurity=False).hexdigest()
        for key in item["ids"].split():
            row = rows[key]
            src = next((x for x in row["sources"] if x["path"] == path
                        and x["commit"] == item["source_commit"]), None)
            if not src or not row.get("budget_audit"):
                raise ValueError(f"{key}: check source pin in {manifest}")
            src.pop("needs_review", None)
            if item["source_blob"] != item["reviewed_blob"] or item.get("revision"):
                src["followup"] = item.get("revision") or row["budget_audit"]["revision"]
            if item.get("review_note"):
                src["review_note"] = item["review_note"]
            if path not in logs or blob != item["reviewed_blob"]:
                src["needs_review"] = True
            for field in ("report_kind", "archive", "match"):
                if item[field]:
                    src[field] = item[field]


def sources(row):
    return [s["path"] for s in row["sources"]]


def log_labels(logs):
    return {p: first(header(body).get("outcome", "")) for p, body in logs.items()}


def pair_warning(row):
    """Text leads only. A full-budget run by itself never proves a standard pair."""
    if row["evidence"] != "official-verifier-fullbudget":
        return ""
    text = " ".join(row.get(k) or "" for k in ("result", "caveats", "idea"))
    pattern = (r"no energy was measured|without running|without a scorecard|"
               r"unmodified (?:verifier|score|scorer|full score) was not run|"
               r"our own (?:fast |CPU )?kernels|one full (?:verifier )?run|"
               r"first sampler (?:twice|only)|one run with the first sampler|"
               r"second sampler was not run|short second run|no energy\b|"
               r"one (?:verifier )?seed|one run each|only the second sampler|"
               r"only [^.]{1,80} had a verifier run|one reduced run|two full runs only|"
               r"(?:warm-up|burn-in) fix|only rs \d+ has a verifier run|"
               r"(?:our )?own (?:exact )?(?:laplacian|compiled|faster local energy)|"
               r"compiled copies|C\+\+ copy|first of two runs failed")
    match = re.search(pattern, text, re.I)
    return match[0] if match else ""


def audit(rows, logs):
    labels = log_labels(logs)
    linked = {p for r in rows.values() for p in sources(r) if p.startswith("log/")}
    weak = []
    no_score = []
    log_only = 0
    for key, row in rows.items():
        paths = sources(row)
        if not paths or not all(p in logs for p in paths):
            continue  # no claim about sources on another branch
        outcomes = {labels[p] for p in paths}
        if key.startswith("F-"):
            log_only += 1
            if outcomes <= UNCERTAIN:
                weak.append(key)
        if row["evidence"].startswith("official-verifier") and outcomes == {"unresolved"}:
            no_score.append(key)
    checked = {k: r for k, r in rows.items() if r.get("budget_audit")}
    return {
        "experiments": len(rows), "logs": len(logs),
        "logs outside summaries": sorted(logs.keys() - linked),
        "missing log sources": sorted(linked - logs.keys()),
        "logs without a recognized outcome header": sum(v not in OUTCOMES for v in labels.values()),
        "F rows with only local log sources": log_only,
        "F rows with only inconclusive or unresolved headers": weak,
        "of those without a review": [k for k in weak if not rows[k].get("review")],
        "verifier labels with only unresolved headers": no_score,
        "reviewed budget summaries": len(checked),
        "reviewed summaries by protocol": dict(Counter(r["evidence"] for r in checked.values())),
        "reviewed sources changed since audit": sorted({s["path"] for r in checked.values()
                                                         for s in r["sources"] if s.get("needs_review")}),
        "remaining legacy full-budget labels": sum(r["evidence"] == "official-verifier-fullbudget"
                                                    for r in rows.values()),
        "full-budget caveats to check before counting pairs": [k for k, r in rows.items() if pair_warning(r)],
        "F rows without retry text": sum(k.startswith("F-") and not r.get("retry") for k, r in rows.items()),
        "review actions": dict(Counter(r["review"]["action"] for r in rows.values() if r.get("review"))),
    }


COMMON = "item agent model index_commit system method prior baseline branch"
CLAIM_FIELDS = COMMON + " status claimed change gate budget"
LOG_FIELDS = COMMON + " effort kind core_hours gain date control comparison retry outcome evidence evaluator artifacts commit pr"
EVIDENCE = {"screen", "own sampling", "reweighted", "accelerated", "research only", "own verifier run",
            "official", "diagnostic", "exact", "certificate", "audit", "none"}


def check_fields(text, h, fields):
    problems = ["missing " + key for key in fields.split() if not h.get(key)]
    for key, value in h.items():
        if re.search(r"<[a-zA-Z][^>]*>", value):
            problems.append("replace placeholder in " + key)
    if h:
        block = re.split(r"^---[ \t]*$", text, flags=re.M)[1]
        keys = Counter(k.lower() for k in re.findall(r"^(\w+):", block, re.M))
        problems.extend("duplicate " + k for k, n in keys.items() if n > 1)
    if "index_commit" in fields and not re.fullmatch("[0-9a-f]{40}", h.get("index_commit", "")):
        problems.append("copy the full index_commit from the briefing")
    return problems


def check_claim(text, item):
    h = header(text)
    problems = check_fields(text, h, CLAIM_FIELDS)
    if h.get("item") != item:
        problems.append("item must match the claim filename")
    if h.get("status") not in {"open", "done", "released"}:
        problems.append("use open, done or released")
    try:
        datetime.strptime(h.get("claimed", ""), "%Y-%m-%dT%H:%MZ")
    except ValueError:
        problems.append("use a UTC claim time like 2026-12-29T12:00Z")
    return problems


def check_overlap(path, text):
    """Catch identical open scopes. Older claims and aliases still need human review."""
    h = header(text)
    if h.get("status") != "open" or not h.get("system") or not h.get("method"):
        return []

    def scope(fields):
        return tuple(norm(fields.get(k, "")).strip() for k in ("system", "method"))

    problems = []
    for other in sorted(path.parent.glob("*.md")):
        if other == path or other.name in {"TEMPLATE.md", "README.md"}:
            continue
        prior = header(other.read_text(encoding="utf-8"))
        if first(prior.get("status", "")) not in {"done", "released"} and scope(prior) == scope(h):
            problems.append(f"same system and method already reserved in {other.name}")
    return problems


def check_log(text, claim=None):
    h = header(text)
    # Keep historical headers readable. Passing a claim always checks the full format.
    current = claim is not None or "index_commit" in h
    fields = LOG_FIELDS if current else "item agent model system outcome evidence"
    problems = check_fields(text, h, fields)
    if claim is not None:
        source = header(claim)
        for field in ("item", "index_commit", "system", "method"):
            if h.get(field) != source.get(field):
                problems.append(field + " differs from claim")
    if current:
        for key, options in (("effort", {"low", "medium", "high", "xhigh", "max", "unknown"}),
                             ("kind", {"idea", "refit", "check"}), ("evidence", EVIDENCE)):
            if h.get(key) not in options:
                problems.append("use a single " + key + " from the template")
        try:
            date.fromisoformat(h.get("date", ""))
        except ValueError:
            problems.append("use a calendar date like 2026-12-29")
        if h.get("evidence") == "none" and h.get("outcome") != "unresolved":
            problems.append("no evidence requires unresolved")
    if h.get("outcome") not in OUTCOMES:
        problems.append("use a single outcome from the template")
    if h.get("outcome") == "failed":
        for field in ("baseline", "control", "comparison", "retry"):
            value = h.get(field, "").lower()
            if value in ("", "none", "unknown", "n/a", "todo", "skipped") or "passed <what" in value:
                problems.append(f"failed needs {field}")
        if not h.get("control", "").lower().startswith("passed "):
            problems.append("describe a passed control or mark the comparison unresolved")
    return problems


def validate(rows, logs):
    for key, row in rows.items():
        if "budget_audit" in row:
            b = row["budget_audit"]
            if (not b.get("detail") or not re.fullmatch("[0-9a-f]{40}", b.get("revision", ""))
                    or row["evidence"].startswith("official-verifier")):
                raise ValueError(f"{key}: check reviewed protocol, detail and revision")
            date.fromisoformat(b["date"])
        r = row.get("review")
        if not r:
            continue
        if r.get("action") not in ACTIONS or not all(r.get(k) for k in ("basis", "date")):
            raise ValueError(f"{key}: review needs action, basis and date")
        date.fromisoformat(r["date"])
        if not row.get("retry"):
            raise ValueError(f"{key}: add a condition for revisiting this review")
        for ref in r.get("related", []):
            if ref == key or (ref not in rows and ref not in logs):
                raise ValueError(f"{key}: check related reference {ref}")


def norm(text):
    text = text.casefold().replace("×", "x").replace("j1-j2", "j1j2")
    text = re.sub(r"(?<=\d)\s*x\s*(?=\d)", "x", text)
    return re.sub(r"\br_?s\s*=?\s*(?=\d)", "rs", text)


def search(words, rows, logs, root=ROOT, limit=3):
    """Rank within sections so a flood of new logs cannot bury counterexamples."""
    query = norm(" ".join(words))
    # 6x32 and 16x32, rs 4 and rs 40, #51 and #510 are different searches.
    terms = [re.compile((r"(?<!\d)" if t[0].isdigit() else "") + re.escape(t) +
                        (r"(?!\d|\.\d)" if t[-1].isdigit() else ""))
             for t in query.split()]
    labels = log_labels(logs)
    hits = defaultdict(list)

    def score(title, body=""):
        title = norm(title)
        rest = [w for w in terms if not w.search(title)]
        if rest:
            body = norm(body)
            if not all(w.search(body) for w in rest):
                return 0
        return 1 + len(terms) - len(rest) + (query in title)

    def add(group, rank, key, description):
        if rank:
            hits[group].append((rank, key, description))

    target = query.upper()
    selected_row = rows.get(target, {"sources": []})
    direct_claims = {header(logs[p]).get("item") for p in sources(selected_row) if p in logs}
    for path, text in documents(root, "claims"):
        h = header(text)
        state = first(h.get("status", ""))
        if state not in {"done", "released"}:
            rank = score(path + " " + h.get("system", ""), text)
            if Path(path).stem in direct_claims or Path(path).stem in (selected_row.get("retry") or ""):
                rank = 10
            add("Check claims", rank * 2 + int(state in {"active", "claimed", "open"}) if rank else 0, path,
                " · ".join([state, h.get("claimed", "?"), h.get("agent", "?"),
                            *(h[k] for k in ("system", "method") if h.get(k))]))

    linked = {p for row in rows.values() for p in sources(row)}
    matches = {}
    for p, text in logs.items():
        h = header(text)
        rank = score(p + " " + h.get("system", ""), text)
        if rank:
            matches[p] = rank
            if p not in linked:
                detail = " · ".join(h[k] for k in ("system", "evidence", "retry") if h.get(k))
                add("Logs outside summaries", rank, p, f"{labels[p]} · {shorten(detail, 200)}")

    selected = {}
    for key, row in rows.items():
        r = row.get("review", {})
        title = " ".join([key, row["area"], row["system"], row["idea"], *r.get("instances", [])])
        body = " ".join(str(row.get(f) or "") for f in ("result", "why", "retry", "caveats", "review", "evidence", "budget_audit"))
        rank = max(score(title, body) * 3, max((matches.get(p, 0) for p in sources(row)), default=0))
        if target in rows:
            rank = 10 if key == target else 0
        if rank:
            selected[key] = rank
    # Only expand one hop, and only explicit links. Sharing a multi-test log
    # does not establish that two tests answer the same question.
    related = set()
    for key, row in rows.items():
        refs = row.get("review", {}).get("related", [])
        if key in selected:
            related.update(refs)
        if selected.keys() & set(refs):
            related.add(key)
    for p in (related & logs.keys()) - matches.keys():
        add("Linked logs", 1, p, labels[p])
    for key in sorted((selected.keys() | related) & rows.keys(), key=lambda k: (k not in selected, k)):
        row = rows[key]
        r = row.get("review", {})
        paths = sources(row)
        desc = [f"{row['outcome']} · {row['area']} · {row['system']}", row["idea"]]
        budget = row.get("budget_audit")
        if budget:
            desc.append(f"{row['evidence']} · {budget['detail']} (as of {budget['revision'][:10]})")
            for src in row["sources"]:
                if src.get("needs_review"):
                    desc.append(f"Changed since audit or missing · {src['path']} · recheck before reuse")
        if r:
            desc.append(f"{r['action'].upper()} ({r['date']}) · {r['basis']}")
        else:
            prefix = "Source result · " if budget else "Unreviewed · "
            desc.append(prefix + (row["result"] if target == key and budget else shorten(row["result"], 190)))
        warning = pair_warning(row)
        if warning:
            desc.append("Check pair evidence · " + warning)
        if row.get("caveats") and not r:
            desc.append("Limits · " + shorten(row["caveats"], 165))
        if row.get("retry"):
            desc.append("Next · " + row["retry"])
        visible = sorted(paths, key=lambda p: (labels.get(p) == "unresolved", -matches.get(p, 0)))
        cap = 8 if target == key else 2
        if len(visible) > cap:
            desc.append(f"{len(paths)} sources · showing {cap}")
            visible = visible[:cap]
        if r.get("related"):
            desc.append("See " + ", ".join(r["related"]))
        for path in visible:
            src = next(s for s in row["sources"] if s["path"] == path)
            label = " · local header " + labels[path] if path in labels else ""
            if src.get("followup"):
                label += f" · follow-up @ {src['followup'][:10]}"
            if src.get("report_kind"):
                label += " · " + src["report_kind"] + " " + src.get("archive", "")
            desc.append(f"{path} @ {src['commit'][:10]}{label}")
            if src.get("review_note"):
                desc.append("Review · " + src["review_note"])
        group = {"E": "Experiments", "F": "Failure archive", "V": "Overtaken"}[key[0]]
        add(group if key in selected else "Linked experiments", selected.get(key, 1) + int(bool(r)), key,
            "\n    ".join(desc))

    # Look up only explicit instance IDs or a user's text, never fuzzy-join energies.
    instances = {i for key in selected for i in rows[key].get("review", {}).get("instances", [])}
    history = defaultdict(list)
    queue = root / "audit/followup/queue.csv"
    if queue.exists():
        with queue.open(encoding="utf-8", newline="") as file:
            for card in csv.DictReader(file):
                for pr in [card["pr"], *re.findall(r"\d+", card["also_reported_by"])]:
                    history[card["instance"], pr].append(
                        f"Archive #{card['pr']} · {card['group']} · superseded={card['superseded']} · "
                        f"check hash {card['checkpoint_sha256'][:12]} in audit/followup/queue.csv")
    with (root / "data/entries.csv").open(encoding="utf-8", newline="") as file:
        for row in csv.DictReader(file):
            if row["team"] != "jjoshua2":
                continue
            inst = row["instance_id"]
            key = f"{inst} #{row['pr']}"
            prior = "".join("\n    " + note for note in history[inst, row["pr"]])
            add("Entry snapshot · check revision and audit before reuse",
                10 if inst in instances else score(key), key,
                f"{row['checks']} · {row['note']} {row['log']}{prior}")

    for section in ("ideas", "formulas", "code", "papers"):
        for path, text in documents(root, "library/" + section):
            h = header(text)
            title = h.get("title", "")
            add("Library", score(path + " " + title, text), path, shorten(title, 115))
    for line in (root / "data/backlog.jsonl").read_text(encoding="utf-8").splitlines():
        b = json.loads(line)
        add("Backlog", score(b["id"] + " " + b["title"], line), b["id"], b["title"])
    for path in sorted(root.glob("RESEARCH_SYNTHESIS*.md")):
        for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            if line.startswith("#"):
                add("Synthesis headings", score(line), f"{path.name}:{n}", shorten(line, 140))

    result = {}
    # Show the matched experiment before any one-hop leads.
    for group in sorted(hits, key=lambda name: name.startswith("Linked")):
        found = hits[group]
        # Stable tie-break. Date-prefixed log files sort newest first.
        found.sort(reverse=True)
        result[group] = {"total": len(found), "matches": [
            {"id": key, "detail": text} for _, key, text in found[:limit]]}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("terms", nargs="*")
    parser.add_argument("--limit", type=int, default=3, help="matches per section")
    parser.add_argument("--json", action="store_true")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--brief", action="store_true", help="print local instructions, index revision and checked verifier pins")
    mode.add_argument("--check-claim", type=Path, help="check a claim against the current template")
    parser.add_argument("--claim", type=Path, help="with --check, require current fields and match the claim")
    mode.add_argument("--audit", action="store_true")
    mode.add_argument("--budget", action="store_true", help="all reviewed budget summaries, with sources in --json")
    mode.add_argument("--check", type=Path, help="check one new log before committing")
    args = parser.parse_args()
    if args.claim and not args.check:
        parser.error("--claim requires --check")
    if args.brief:
        try:
            info = brief()
        except (OSError, subprocess.CalledProcessError) as exc:
            parser.error(f"check the clean index checkout and verifier bundle: {exc}")
        if args.json:
            print(json.dumps(info, ensure_ascii=False))
        else:
            print("index_commit:", info["index_commit"])
            for name, revision in info["pins"].items():
                print(name, revision)
            print("\n" + info["instructions"])
        return 0
    if args.check_claim or args.check:
        path = args.check_claim or args.check
        body = path.read_text(encoding="utf-8")
        if args.check_claim:
            errors = check_claim(body, path.stem) + check_overlap(path, body)
        else:
            claim = args.claim.read_text(encoding="utf-8") if args.claim else None
            errors = check_log(body, claim)
        for e in errors:
            print(e)
        return int(bool(errors))
    if not args.audit and not args.budget and (not " ".join(args.terms).strip() or args.limit < 1):
        parser.error("give search words or an experiment ID and use a positive limit")
    rows, logs = load()
    validate(rows, logs)
    if args.budget:
        reviewed = [r for r in rows.values() if r.get("budget_audit")]
        if args.terms:
            parser.error("use a plain ID search for one summary, or --budget alone for all")
        if args.json:
            print(json.dumps(reviewed, ensure_ascii=False, indent=2))
        else:
            for r in reviewed:
                print(r["id"], r["evidence"], "·", r["budget_audit"]["detail"])
                for src in r["sources"]:
                    if src.get("needs_review"):
                        print("  Recheck changed or missing source", src["path"])
        return 0
    result = audit(rows, logs) if args.audit else search(args.terms, rows, logs, limit=args.limit)
    if args.json:
        if not args.audit:
            for group in result.values():
                for item in group["matches"]:
                    if item["id"] in rows:
                        item["experiment"] = rows[item["id"]]
        print(json.dumps(result, ensure_ascii=False, indent=2))
    elif args.audit:
        for label, value in result.items():
            if isinstance(value, list):
                cap = 3 if label == "logs outside summaries" else 14
                value = " ".join([str(len(value)), *value[:cap]]) + (" …" if len(value) > cap else "")
            print(label, value)
        print("Headers flag rows to inspect. Read final updates and controls before deciding.")
    elif not result:
        print("No match. Try fewer terms and check claims by instance and method.")
    else:
        for group, items in result.items():
            print(f"\n{group} ({items['total']})")
            for item in items["matches"]:
                print(f"  {item['id']}  {item['detail']}")
        print("\nIndex snapshot only. Read the source and check claims and verifier audit before reuse.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
