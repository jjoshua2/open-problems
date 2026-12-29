"""Publish the batch shown to jjoshua2 on 2026-12-29, one step after the other. Run by jjoshua2, with gh signed in, on Linux or WSL.
Usage: python3 publish_batch7.py "AI MODEL NAME" [--dry] [--skip STEP ...]        STEP is one of the names that --dry prints
--dry changes nothing online. It prints every write the real run would make, and saves the public texts to publish-batch7/texts.md.
It asks nothing on the way. A step that fails is reported and the next one starts. It can be run again: finished steps are skipped, and nothing is opened twice.
All texts come from one file, batch7.json, fetched at a fixed commit. An entry opens only if its branch holds the state and the energy that its text gives.
The name goes on every new entry as its AI model, and in the last step (--skip rename leaves it out) on #221 and #222, where nothing else changes.
Needs git, gh and Python 3.11 or later. It uploads no large file."""
import base64, hashlib, json, os, re, shutil, subprocess, sys, time, urllib.error, urllib.request
R = "jjoshua2/open-problems"; UP = "quantum-many-body-leaderboard/open-problems"; A = "jjoshua2/qmbl-artifacts"; W = os.path.abspath("publish-batch7")
SRC = "48fea5a8ef2cdf856d9a33ebc9e7302b5b8db881"; DIR = "research/heg3d-fcc/claude-q15/submit"      # the commit that holds batch7.json
NAMES = json.loads(r"""{"models": ["ChatGPT Codex + Grok Bot + Claude", "Claude", "Claude Fable 5.2", "Claude Opus 5.5", "Claude Opus 5.6", "Codex/ChatGPT", "Gemini 4 Neon", "GPT-6.3 Astra", "gpt-oss-120b", "Grok Bot", "Mistral Small 3.1", "multiple AI systems under the account owner (incl. Muse Spark)", "Muse Spark", "Muse Spark 1.3", "SWE-2.1", "SWE-2.1 Max"], "harnesses": ["agent CLIs", "Claude Code", "Codex CLI", "Devin", "Grok Bot", "Hermes Agent", "Muse", "own scripts"]}""")
class Stop(Exception): pass
def gh(*a, **k): return subprocess.run(["gh", *a], check=True, text=True, stdout=subprocess.PIPE, **k).stdout
def api(path, method=None, **body): return json.loads(gh("api", *(["-X", method] if method else []), path, *(["--input", "-"] if body else []), **(dict(input=json.dumps(body)) if body else {})))
def file(ref, path): return gh("api", f"repos/{R}/contents/{path}?ref={ref}", "-H", "Accept: application/vnd.github.raw")
def there(url):
    try: return urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60).status == 200
    except urllib.error.HTTPError as e:
        if e.code == 404: return False
        raise
def field(t, k): m = re.search(r'^\s*%s: "?([^"\n]+)' % k, t, re.M); return m and m[1]
def shared(text, names):
    """The leaderboard's agents.json with the missing names added after its last entry, byte for byte as agents/agents_json.py on research-index writes it."""
    have = json.loads(text)
    for k in names:
        new = sorted(set(names[k]) - set(have[k]), key=lambda s: (s.lower(), s)); m = re.search(r'("%s": \{\n.*?)(\n  \})' % k, text, re.S)
        if new: text = text[:m.end(1)] + "".join(",\n    " + json.dumps(n, ensure_ascii=False) + ": []" for n in new) + text[m.start(2):]
    got = json.loads(text); assert all(set(names[k]) | set(have[k]) == set(got[k]) and all(got[k][n] == have[k][n] for n in have[k]) for k in names); return text
def put(branch, path, text, message):
    """Write one file on a branch of the fork, unless it is there already. True if it was written."""
    f = api(f"repos/{R}/contents/{path}?ref={branch}")
    if base64.b64decode(f["content"]).decode() == text: return False
    if dry: print("  would change", branch, path); return True
    api(f"repos/{R}/contents/{path}", "PUT", message=message, content=base64.b64encode(text.encode()).decode(), sha=f["sha"], branch=branch); return True
def pull(e):
    if dry: print(f"  would open a pull request: {e['title']}   (from {e['branch']})"); texts.append((e["title"], e["body"])); return
    have = api(f"repos/{UP}/pulls?state=all&head=jjoshua2:{e['branch']}")
    if have: print(f"  {have[0]['html_url']} (already there, {have[0]['state']})", flush=True); return
    print("  " + api(f"repos/{UP}/pulls", "POST", title=e["title"], body=e["body"], head=f"jjoshua2:{e['branch']}", base="main")["html_url"], flush=True); time.sleep(1)
def newer():
    """The entries of jjoshua2 that were opened after this batch was prepared: (cell, method folder) -> pull request."""
    if "newer" not in memo:
        got, page = {}, 1
        while True:
            P = api(f"repos/{UP}/pulls?state=open&sort=created&direction=desc&per_page=50&page={page}")
            for p in P:
                if p["number"] > M["known"] and p["user"]["login"] == "jjoshua2":
                    for f in api(f"repos/{UP}/pulls/{p['number']}/files?per_page=100"):
                        m = re.match(r"submissions/(.+)/[\d-]+_jjoshua2_(.+)/metadata\.yaml$", f["filename"])
                        if m and f["status"] != "removed": got[m[1], m[2]] = (p["number"], p["head"]["ref"])
            if len(P) < 50 or P[-1]["number"] <= M["known"]: break
            page += 1
        memo["newer"] = got
    return memo["newer"]
def ready(e):
    """Why an entry can't open now, or None."""
    try: t = file(e["branch"], e["meta"])
    except subprocess.CalledProcessError: return "its branch is not on GitHub"
    if field(t, "checkpoint_sha256") != e["sha256"] or field(t, "energy_per_site") != e["energy"] or field(t, "instance") != e["instance"]: return "its branch does not hold the state that the text describes"
    m = re.match(r"submissions/(.+)/[\d-]+_jjoshua2_(.+)/metadata\.yaml$", e["meta"]); twin = newer().get((m[1], m[2]))
    if twin and twin[1] != e["branch"]: return f"#{twin[0]} is open already with the same method on this cell"
    c = re.match(r"https://github\.com/([^/]+/[^/]+)/tree/([0-9a-f]{40})", e["code"])
    if subprocess.run(["gh", "api", f"repos/{c[1]}/commits/{c[2]}", "--jq", ".sha"], capture_output=True).returncode: return "its code is not public yet"
    if not there(e["checkpoint"]): return "its state file is not public yet"
def named(t):
    """The metadata with the typed name as its AI model, and every other line as it is."""
    t, n = re.subn(r'^ai_model: "[^"\n]*"$', lambda m: f"ai_model: {json.dumps(name)}", t, flags=re.M)
    if n != 1: raise Stop("no single ai_model line")
    return t
def rename():
    """The two open entries that the repository's check refuses for their AI name: that one line changes, on their own branches."""
    bad = []
    for e in M["rename"]:
        p = api(f"repos/{UP}/pulls/{e['pr']}")
        if p["state"] != "open": bad.append(f"#{e['pr']} is not open"); continue
        t = file(e["branch"], e["meta"])
        if field(t, "checkpoint_sha256") != e["sha256"] or field(t, "energy_per_site") != e["energy"]: bad.append(f"the branch of #{e['pr']} does not hold the state it had when this was prepared"); continue
        if name not in json.loads(file(e["branch"], "agents.json"))["models"]: bad.append(f"the agents.json of #{e['pr']} does not list this name"); continue
        print(f"  #{e['pr']}: " + (("would be " if dry else "") + "changed" if put(e["branch"], e["meta"], named(t), "Name the AI model") else "has the name already"), flush=True)
    if bad: raise Stop("; ".join(bad))
def entries(group):
    bad = []
    for e in [e for e in M["new"] if e["group"] == group]:
        why = ready(e)
        if why and not (dry and group == "strips"): bad.append(f"{e['instance']} ({why})"); print(f"  not opened: {e['instance']}, {why}", flush=True); continue
        if why: print(f"  (now: {why})")
        t = file(e["branch"], e["meta"]); put(e["branch"], e["meta"], named(t), "Name the AI model"); pull(e)
    if bad: raise Stop("not opened: " + "; ".join(bad))
def agents():
    """One identical agents.json on every branch, so that the pull requests do not clash with each other."""
    t = shared(gh("api", f"repos/{UP}/contents/agents.json?ref=main", "-H", "Accept: application/vnd.github.raw"), NAMES); print("  sha256", hashlib.sha256(t.encode()).hexdigest()); n, bad = 0, []
    for b in [e["branch"] for e in M["new"]] + M["agents_also"]:
        try: n += put(b, "agents.json", t, "agents.json: one list for all our entries")
        except subprocess.CalledProcessError: bad.append(b)
    if dry: texts.append(("agents.json, the same file on all entry branches", "```json\n" + t + "\n```"))
    print(f"  {'would change' if dry else 'changed'} on {n} of {len(M['new']) + len(M['agents_also'])} branches", flush=True)
    if bad: raise Stop("not written on " + ", ".join(bad))
count = lambda g: sum(e["group"] == g for e in M["new"])
if __name__ == "__main__":
    args = sys.argv[1:]; dry = "--dry" in args; skip = args[args.index("--skip") + 1:] if "--skip" in args else []; args = [a for a in (args[:args.index("--skip")] if "--skip" in args else args) if a != "--dry"]; skip = [s for s in skip if s != "--dry"]; memo = {}; texts = []
    if len(args) != 1 or args[0].startswith("-") or args[0].strip() in ("", "AI MODEL NAME", "FILL IN"): sys.exit('Usage: python3 publish_batch7.py "AI MODEL NAME" [--dry] [--skip STEP ...]   with the name of the model between the quotes. Nothing was changed.')
    name = {n.lower(): n for n in NAMES["models"]}.get(args[0].strip().lower(), args[0].strip()); bad = []      # capitals as in the shared list
    if name not in NAMES["models"]: sys.exit(f'Nothing was changed. "{name}" is not one of the names in the shared agents.json. Give one name, exactly as in the list: ' + "; ".join(NAMES["models"]))
    if not sys.platform.startswith("linux"): bad.append("run it on Linux or WSL")
    if sys.version_info < (3, 11): bad.append("it needs Python 3.11 or later")
    if not (shutil.which("git") and shutil.which("gh")): bad.append("git and gh must be installed")
    elif subprocess.run(["gh", "api", "user", "--jq", ".login"], text=True, capture_output=True).stdout.strip() != "jjoshua2" and not dry: bad.append("gh must be signed in as jjoshua2 (gh auth login)")
    if bad: sys.exit("Nothing was changed. Before it can start: " + "; ".join(bad) + ".")
    print(f'The AI name on the entries: "{name}"')
    M = json.loads(file(SRC, DIR + "/batch7.json"))
    STEPS = [("agents", "One shared agents.json on all entry branches", agents), ("fcc", f"{count('fcc')} electron gas entries, fcc cell", lambda: entries("fcc")), ("rounds", f"{count('rounds')} electron gas entries, fcc cell, of the stronger kind", lambda: entries("rounds")), ("others", f"{count('others')} other new entries", lambda: entries("others")), ("rename", "The AI name on " + " and ".join(f"#{e['pr']}" for e in M["rename"]) + ", which are open already", rename)]
    unknown = [s for s in skip if s not in [x[0] for x in STEPS]]
    if unknown: sys.exit(f"Nothing was changed. No step is called {', '.join(unknown)}. The steps: " + ", ".join(x[0] for x in STEPS))
    os.makedirs(W, exist_ok=True); log = W + "/done.json"; done = json.load(open(log)) if os.path.exists(log) else []; failed = []; left = []
    for i, (key, what, do) in enumerate(STEPS, 1):
        print(f"\n{i}/{len(STEPS)} {what}" + (f"   [{key}]" if dry else ""), end="", flush=True); mark = f"{key}@{SRC}"      # a finished step counts only for the same commit of the texts
        if key in skip: print(": left out"); continue
        if mark in done and not dry: print(": finished earlier"); continue
        print(flush=True)
        try: more = do()
        except Exception as e:
            why = str(e) if isinstance(e, Stop) else f"{type(e).__name__} {e}" if not isinstance(e, subprocess.CalledProcessError) else f"this call failed: {' '.join(map(str, e.cmd))[:200]}"
            failed.append(f"{i}/{len(STEPS)} {what}: {why}"); print(f"  THIS STEP FAILED: {why}\n  Going on with the next one.", flush=True); continue
        if more: left += more; continue      # looked at again in the next run
        if not dry: done.append(mark); json.dump(done, open(log, "w"))
    if dry: open(W + "/texts.md", "w").write("".join(f"# {t}\n\n{b}\n\n---\n\n" for t, b in texts)); print(f"\nPractice run: nothing was changed. The {len(texts)} public texts are in {W}/texts.md")
    if left and not dry: print("\nPages left as they are, because their branches do not hold the new states: " + ", ".join(left))
    if failed: sys.exit("\nFAILED STEPS:\n" + "\n".join(failed) + "\nAll other steps are finished. Run the same command again: it does only what is missing. If the lines above mention a rate limit, wait an hour first. If it fails again, send Claude these lines.")
    if not dry: print("\nAll steps are finished.")
