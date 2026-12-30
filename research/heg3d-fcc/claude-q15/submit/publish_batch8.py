"""Publish the batch shown to jjoshua2 on 2026-12-30, one step after the other. Run by jjoshua2, with gh signed in, on Linux or WSL.
Usage: python3 publish_batch8.py "AI MODEL NAME" [--dry] [--skip STEP ...]        STEP is one of the names that --dry prints
--dry changes nothing online. It prints every write the real run would make, and saves the public texts to publish-batch8/texts.md.
It asks nothing on the way. A step that fails is reported and the next one starts. It can be run again: finished steps are skipped, and nothing is opened twice.
All texts come from one file, batch8.json, fetched at a fixed commit. An entry opens only if its branch holds the state and the energy that its text gives.
The name goes on every new entry as its AI model. No open entry is changed, apart from the step "close": it closes six entries of ours whose energies were too low, with one comment on each.
Four of them close only once the step "corrections" has opened the entry that stands instead.
The step "strips" joins one state file of 460 MB from its parts, checks it and uploads it to a release of qmbl-artifacts. It needs 2 GB of free disk.
The last step, "j1j2", builds five state files from their packed blocks, checks them and uploads 8.4 GB, one after the other. It needs 3.5 GB of free disk. --skip j1j2 leaves all five out,
--skip 12x12-0.6 only that one. An upload that breaks is cleared and started again, also in the next run.
Needs git, gh and Python 3.11 or later."""
import base64, hashlib, json, os, re, shutil, subprocess, sys, time, urllib.error, urllib.request
R = "jjoshua2/open-problems"; UP = "quantum-many-body-leaderboard/open-problems"; A = "jjoshua2/qmbl-artifacts"; W = os.path.abspath("publish-batch8")
SRC = "13b08f6ea1d55d62f703bfc21713fc0291df12d6"; DIR = "research/heg3d-fcc/claude-q15/submit"      # the commit that holds batch8.json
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
def filled(branch, path):
    """Stops unless GitHub shows the typed name on the branch, and FILL IN nowhere."""
    for k in range(12):
        t = file(branch, path)
        if field(t, "ai_model") == name and "FILL IN" not in t: return
        time.sleep(5)
    raise Stop(f"the AI model name is not on {branch}, so nothing was opened for it")
def entries(group):
    bad = []
    for e in [e for e in M["new"] if e["group"] == group]:
        why = ready(e)
        if why and not (dry and group == "strips"): bad.append(f"{e['instance']} ({why})"); print(f"  not opened: {e['instance']}, {why}", flush=True); continue
        if why: print(f"  (now: {why})")
        t = file(e["branch"], e["meta"]); put(e["branch"], e["meta"], named(t), "Name the AI model")
        if not dry:
            try: filled(e["branch"], e["meta"])
            except Stop as x: bad.append(str(x)); print(f"  not opened: {x}", flush=True); continue
        pull(e)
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
def release(tag, title, notes):
    """The names of the finished files in a release of the artifacts repository. Makes the release if needed, and removes files whose upload was interrupted."""
    p = subprocess.run(["gh", "api", f"repos/{A}/releases/tags/{tag}"], text=True, capture_output=True)
    if p.returncode:
        if dry: return []
        gh("release", "create", tag, "-R", A, "--latest=false", "--title", title, "--notes", notes); return []
    got = json.loads(p.stdout)["assets"]
    for a in got:
        if a["state"] != "uploaded" and not dry: gh("api", "-X", "DELETE", f"repos/{A}/releases/assets/{a['id']}"); print(f"  removed the unfinished upload of {a['name']}", flush=True)
    return [a["name"] for a in got if a["state"] == "uploaded"]
def upload(tag, path, tries=3):
    """Upload one file with a line of progress every minute. An upload that stands still for ten minutes is stopped, cleared and started again."""
    size, asset = os.path.getsize(path), os.path.basename(path)
    for k in range(tries):
        print(f"  uploading {asset}, {size / 1e6:.0f} MB" + (f", try {k + 1}" if k else ""), flush=True); p = subprocess.Popen(["gh", "release", "upload", tag, path, "-R", A], stdout=subprocess.DEVNULL); t0 = moved = said = time.time(); was = 0
        while p.poll() is None:
            time.sleep(1); now = time.time()
            try: sent = int(re.search(r"rchar: (\d+)", open(f"/proc/{p.pid}/io").read())[1])      # what gh has read, nearly all of it the file
            except (OSError, TypeError): sent = was
            if sent - was > 1e5: was, moved = sent, now
            if now - said > 60: said = now; print(f"    {min(100, 100 * sent // size)}% read, {(now - t0) / 60:.0f} min", flush=True)
            if now - moved > 600: print("    no progress for 10 minutes, stopping this upload", flush=True); p.kill(); p.wait()
        time.sleep(5)
        if asset in release(tag, "", ""): return      # looks at GitHub, and removes the file if only a part arrived
    raise Stop(f"{asset} did not arrive after {tries} tries")
def space(gb):
    if shutil.disk_usage(W).free < gb * 1e9: raise Stop(f"this step needs {gb} GB of free disk, and {shutil.disk_usage(W).free / 1e9:.1f} GB are free here")
def sparse(d, sha, *paths):
    """Fetch only some paths of one commit of the fork."""
    git = lambda *c: subprocess.run(["git", "-C", d, *c], check=True)
    if not os.path.isdir(d + "/.git"): subprocess.run(["git", "init", "-q", d], check=True); git("remote", "add", "origin", f"https://github.com/{R}")
    git("sparse-checkout", "set", "--no-cone", *paths); git("fetch", "-q", "--depth", "1", "--filter=blob:none", "origin", sha); git("checkout", "-q", "--force", "--detach", sha)
def close():
    """Close entries of ours whose energy was too low, each with one comment. One that QMBL is measuring, or that is not what it was, stays as it is."""
    bad = []
    for c in M["close"]:
        n = c["pr"]
        if dry: print(f"  would close #{n}, with one comment"); texts.append((f"Comment on #{n}, which closes", c["comment"].replace("{keep}", str(c["keep"] or "(the number of the new entry)")))); continue
        try:
            p = api(f"repos/{UP}/pulls/{n}")
            if p["state"] != "open": print(f"  #{n} is closed already", flush=True); continue
            if any("measuring" in l["name"].lower() for l in p["labels"]): print(f"  #{n} LEFT OPEN: QMBL is measuring it", flush=True); continue
            t = file(c["branch"], c["meta"])
            if p["user"]["login"] != "jjoshua2" or p["head"]["ref"] != c["branch"] or field(t, "checkpoint_sha256") != c["sha256"] or field(t, "energy_per_site") != c["energy"]: raise Stop("it is not what it was")
            keep = c["keep"]
            if c["keep_branch"]:
                q = api(f"repos/{UP}/pulls?state=open&head=jjoshua2:{c['keep_branch']}")
                if not q: raise Stop("the entry that should stand instead is not open")
                keep = q[0]["number"]
            elif keep and api(f"repos/{UP}/pulls/{keep}")["state"] != "open": raise Stop(f"#{keep}, which should stand instead, is not open")
            say = c["comment"].replace("{keep}", str(keep))
            if not any(x["user"]["login"] == "jjoshua2" and x["body"].strip() == say for x in api(f"repos/{UP}/issues/{n}/comments?per_page=100")): api(f"repos/{UP}/issues/{n}/comments", "POST", body=say)
            api(f"repos/{UP}/pulls/{n}", "PATCH", state="closed"); print(f"  closed #{n}", flush=True); time.sleep(1)
        except (Stop, subprocess.CalledProcessError) as x: bad.append(f"#{n} ({x if isinstance(x, Stop) else 'a call failed'})"); print(f"  not closed: {bad[-1]}", flush=True)
    if bad: raise Stop("not closed: " + "; ".join(bad))
def strips():
    """The sampled t-J cylinder: joins its state from its parts, checks it, uploads it, and opens the entry."""
    S = M["states"]; have = release(S["tag"], "t-J cylinder states", "Matrix product states of t-J cylinders, as parameter files for the leaderboard verifier. Apache-2.0.")
    for f in S["files"]:
        if f["asset"] in have: print(f"  {f['asset']} is uploaded already", flush=True); continue
        if dry: print(f"  would join {f['asset']} ({f['size'] / 1e6:.0f} MB) from its parts and upload it to the release {S['tag']} of {A}"); continue
        space(2); d = f"{W}/state"; shutil.rmtree(d, ignore_errors=True); sparse(d, S["commit"], f"/{S['dir']}/{f['asset']}/"); out = f"{W}/{f['asset']}"; h = hashlib.sha256()
        with open(out, "wb") as o:
            for p in sorted(os.listdir(f"{d}/{S['dir']}/{f['asset']}")): b = open(f"{d}/{S['dir']}/{f['asset']}/{p}", "rb").read(); o.write(b); h.update(b)
        shutil.rmtree(d)
        if h.hexdigest() != f["sha256"]: raise Stop(f"{f['asset']} is not the scored file")
        upload(S["tag"], out); os.remove(out)
    entries("strips")
def j1j2():
    """J1-J2 states, one after the other. Their own build.py makes each state file from its packed blocks and checks it, this script fills in the name and uploads the file, and their finish.py opens the page. Nothing opens while the name is missing on the branch."""
    C = M["j1j2"]; X = json.loads(file(C["commit"], C["dir"] + "/entries.json")); have = release(C["tag"], "Cylinder DMRG states", "Matrix product states for lattice cylinders, in the qmbl-mps format of the leaderboard verifier. Apache-2.0."); py = W + "/venv/bin/python"; bad = []
    for k in C["entries"]:
        e = X[k]; f = f"{W}/{e['asset']}"; d = f"{W}/j1j2"
        if k in skip: print(f"  {k}: left out"); continue
        m = re.match(r"submissions/(.+)/[\d-]+_jjoshua2_(.+)/metadata\.yaml$", e["metadata"]); twin = newer().get((m[1], m[2]))
        if twin and twin[1] != e["branch"]: bad.append(f"{k} (#{twin[0]} is open already with the same method on this cell)"); print(f"  not opened: {bad[-1]}", flush=True); continue
        if dry:
            print(f"  {k}: {e['asset']} is uploaded already" if e["asset"] in have else f"  {k}: would build {e['asset']} and upload it to the release {C['tag']} of {A}")
            if "files" in e: print(f"  would write the new files of the entry on {' or '.join(e['branches'])} and replace its title and text: {e['title']}"); texts.append((e["title"], e["body"]))
            else: pull(e)
            continue
        try:
            t = file(e["branch"], e["metadata"])
            if field(t, "checkpoint_sha256") != e["sha256"] or f"**Instance:** {field(t, 'instance')}\n" not in e["body"] or field(t, "energy_per_site") not in e["body"]: raise Stop("its branch does not hold the state that the text describes")
            shutil.rmtree(d, ignore_errors=True); up = e["asset"] in have
            if not up: space(3.5)
            sparse(d, C["commit"], *(f"/{C['dir']}/{x}" for x in ("finish.py", "build.py", "entries.json", "updates/")), *([] if up else [f"/{C['dir']}/packed/{e['packed']}/"]))
            if not os.path.exists(W + "/venv/bin/pip"): subprocess.run([sys.executable, "-m", "venv", W + "/venv"], check=True)
            subprocess.run([W + "/venv/bin/pip", "install", "-q", "--disable-pip-version-check", "numpy", "h5py==3.16.0"], check=True)
            if not up:
                if subprocess.run([py, f"{d}/{C['dir']}/build.py", f"{d}/{C['dir']}/packed/{e['packed']}", f, e["sha256"]], cwd=W).returncode: raise Stop(f"{e['asset']} is not the scored file")
                upload(C["tag"], f); os.remove(f)
            put(e["branch"], e["metadata"], named(file(e["branch"], e["metadata"])), "Name the AI model"); filled(e["branch"], e["metadata"])
            if subprocess.run([py, f"{d}/{C['dir']}/finish.py", name, k], cwd=W).returncode: raise Stop("finish.py ended with an error (see the lines above)")
        except (Stop, subprocess.CalledProcessError) as x: bad.append(f"{k} ({x if isinstance(x, Stop) else 'a call failed: ' + ' '.join(map(str, x.cmd))[:150]})"); print(f"  {bad[-1]}\n  Going on with the next one.", flush=True)
    if bad: raise Stop("; ".join(bad))
count = lambda g: sum(e["group"] == g for e in M["new"])
if __name__ == "__main__":
    args = sys.argv[1:]; dry = "--dry" in args; skip = args[args.index("--skip") + 1:] if "--skip" in args else []; args = [a for a in (args[:args.index("--skip")] if "--skip" in args else args) if a != "--dry"]; skip = [s for s in skip if s != "--dry"]; memo = {}; texts = []
    if len(args) != 1 or args[0].startswith("-") or args[0].strip() in ("", "AI MODEL NAME", "FILL IN"): sys.exit('Usage: python3 publish_batch8.py "AI MODEL NAME" [--dry] [--skip STEP ...]   with the name of the model between the quotes. Nothing was changed.')
    name = {n.lower(): n for n in NAMES["models"]}.get(args[0].strip().lower(), args[0].strip()); bad = []      # capitals as in the shared list
    if name not in NAMES["models"]: sys.exit(f'Nothing was changed. "{name}" is not one of the names in the shared agents.json. Give one name, exactly as in the list: ' + "; ".join(NAMES["models"]))
    if not sys.platform.startswith("linux"): bad.append("run it on Linux or WSL")
    if sys.version_info < (3, 11): bad.append("it needs Python 3.11 or later")
    if not (shutil.which("git") and shutil.which("gh")): bad.append("git and gh must be installed")
    elif subprocess.run(["gh", "api", "user", "--jq", ".login"], text=True, capture_output=True).stdout.strip() != "jjoshua2" and not dry: bad.append("gh must be signed in as jjoshua2 (gh auth login)")
    if bad: sys.exit("Nothing was changed. Before it can start: " + "; ".join(bad) + ".")
    print(f'The AI name on the entries: "{name}"')
    M = json.loads(file(SRC, DIR + "/batch8.json"))
    STEPS = [("agents", "One shared agents.json on all entry branches", agents), ("fcc", f"{count('fcc')} electron gas entries, fcc cell", lambda: entries("fcc")), ("rounds", f"{count('rounds')} electron gas entries, fcc cell, of the stronger kind", lambda: entries("rounds")), ("others", f"{count('others')} other new entries", lambda: entries("others")), ("corrections", f"{count('corrections')} entries that correct older ones, fcc cell", lambda: entries("corrections")), ("close", f"Close {len(M['close'])} entries whose energies were too low", close),
             ("strips", f"{count('strips')} t-J entry, 6x16 cylinder (uploads its 460 MB state file first)", strips),
             ("j1j2", f"J1-J2: {M['j1j2']['what']} (builds and uploads their state files, 8.4 GB)", j1j2)]
    unknown = [s for s in skip if s not in [x[0] for x in STEPS] + M["j1j2"]["entries"]]
    if unknown: sys.exit(f"Nothing was changed. No step is called {', '.join(unknown)}. The steps: " + ", ".join(x[0] for x in STEPS) + "; within j1j2: " + ", ".join(M["j1j2"]["entries"]))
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
