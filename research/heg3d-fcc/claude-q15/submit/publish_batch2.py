"""Open the batch of new pull requests shown to jjoshua2 on 2026-12-24, one step after the other. Run by jjoshua2, with gh signed in, on Linux or WSL.
Usage: python3 publish_batch2.py "AI MODEL NAME" [--no-verifier] [--dry]
--no-verifier leaves out the pull request on the verifier.
The step for the page of pull request #220 changes it only when the GPU version of the state is on that branch.
--dry changes nothing online. It prints every write the real run would make, and saves the public texts to publish-batch2/texts.md.
It asks nothing on the way. A step that fails is reported and the next one starts. It can be run again: finished steps are skipped, and nothing is opened twice.
Each step runs a script or takes files that were prepared earlier, fetched at a fixed commit.
Needs git, gh, Python 3.11 or later with venv, and 4.5 GB of disk for building the J1-J2 files. Files go to the folder publish-batch2 in the current directory."""
import base64, hashlib, json, os, re, shutil, subprocess, sys, time, urllib.error, urllib.parse as U, urllib.request
R = "jjoshua2/open-problems"; UP = "quantum-many-body-leaderboard/open-problems"; A = "jjoshua2/qmbl-artifacts"; W = os.path.abspath("publish-batch2")
HC = "46320911f1d13bcf61adc6a511dead6ff32bca56"
J1 = "3bea13e0b69dd07a8aa55798503695fed2b2f588"; JE = ["8x8-0.2", "10x10-0.2", "10x10-0.3", "10x10-0.4", "10x10-0.5"]
P220 = ("submit-hubbard-8x48-176-propagator-backflow-20261223", "submissions/Hubbard/rectangular-8x48_384_P_176_8/2026-12-23_jjoshua2_propagator-backflow-in-plane-stripe/metadata.yaml")
H48 = ("submit-hubbard-6x48-two-body-response-20261224", "submissions/Hubbard/rectangular-6x48_288_P_126_8/2026-12-24_jjoshua2_propagator-two-body-response/metadata.yaml")
MINE = "461f2a1ceb9ca3017a17cc949853b020f03318c2"; DIR = "research/heg3d-fcc/claude-q15/submit"; FCC = (MINE, DIR + "/finish_fcc_batch2.py"); NFCC = 17
NU12 = 13; NUPD = 7
V = "jjoshua2/verifier"; VUP = "quantum-many-body-leaderboard/verifier"; VBASE = "83528b6fd8fe40032b6ff8f5d33c30b8a3db42be"; VBR = "burn-in-low-density-20261224"
VSHA = {"DESIGN.md": "8a87ec51319099d95a279cfc675d96ee13fe5b9e95c8216e651807157615e290", "qrec_verify/continuum.py": "0a6f29a72138ae835026ce6844912e77d099c0ceb015279d53990bbf1e5b4bd5", "tests/test_continuum.py": "8dff68058cce381560082232b3d9196f5fc344bdeddd8cf055612c49ae90e941"}
# names in the shared agents.json: agents/sources.txt on research-index at 00b3e0c37f6a820fe2d4a24e2480d21411c321db, with the rule of agents/agents_json.py there
NAMES = json.loads(r"""{"models": ["ChatGPT Codex + Grok Bot + Claude", "Claude", "Claude Fable 5.2", "Claude Opus 5.5", "Claude Opus 5.6", "Codex/ChatGPT", "Gemini 4 Neon", "GPT-6.3 Astra", "gpt-oss-120b", "Grok Bot", "Mistral Small 3.1", "multiple AI systems under the account owner (incl. Muse Spark)", "Muse Spark", "Muse Spark 1.3", "SWE-2.1", "SWE-2.1 Max"], "harnesses": ["agent CLIs", "Claude Code", "Codex CLI", "Devin", "Grok Bot", "Hermes Agent", "Muse", "own scripts"]}""")
def shared(text, names):
    """The leaderboard's agents.json with the missing names added after its last entry, byte for byte as agents_json.py writes it."""
    have = json.loads(text)
    for k in names:
        new = sorted(set(names[k]) - set(have[k]), key=lambda s: (s.lower(), s)); m = re.search(r'("%s": \{\n.*?)(\n  \})' % k, text, re.S)
        if new: text = text[:m.end(1)] + "".join(",\n    " + json.dumps(n, ensure_ascii=False) + ": []" for n in new) + text[m.start(2):]
    got = json.loads(text); assert all(set(names[k]) | set(have[k]) == set(got[k]) and all(got[k][n] == have[k][n] for n in have[k]) for k in names); return text
class Stop(Exception): pass
def gh(*a, **k): return subprocess.run(["gh", *a], check=True, text=True, stdout=subprocess.PIPE, **k).stdout
def file(sha, path): return gh("api", f"repos/{R}/contents/{path}?ref={sha}", "-H", "Accept: application/vnd.github.raw")
def fetch(sha, path): f = f"{W}/{sha[:8]}_{os.path.basename(path)}"; open(f, "w").write(file(sha, path)); return f
def parse(url): q = U.parse_qs(U.urlsplit(url).query); return dict(branch=U.urlsplit(url).path.split("jjoshua2:open-problems:")[1], title=q["title"][0], body=q["body"][0])
def child(*cmd, cwd=None):
    """Run a prepared script, show its lines, and return the pull request pages it printed."""
    pages = []; p = subprocess.Popen([str(c) for c in cmd], cwd=cwd or W, text=True, stdout=subprocess.PIPE, env=dict(os.environ, PYTHONUNBUFFERED="1"))
    for l in p.stdout:
        if l.startswith(f"https://github.com/{UP}/compare/"): pages.append(parse(l.strip()))
        elif dry and l.startswith("would change") and l.rstrip().endswith(" agents.json"): pass      # listed in step 1
        elif l.strip() and not re.match(r"h = [\d.]+:|.*press Create pull request", l) and not (dry and any(l.strip() == t for t in TITLES)): print("  " + l.rstrip(), flush=True)
    if p.wait(): raise Stop(f"{os.path.basename(str(cmd[1]))} ended with an error (see the lines above)")
    return pages
TITLES = set(); texts = []
def pull(e):
    if dry: print(f"  would open a pull request: {e['title']}   (from {e['branch']})"); texts.append((e["title"], e["body"])); return
    have = json.loads(gh("api", f"repos/{UP}/pulls?state=all&head=jjoshua2:{e['branch']}"))
    if have: print(f"  {have[0]['html_url']} (already there, {have[0]['state']})", flush=True); return
    print("  " + json.loads(gh("api", f"repos/{UP}/pulls", "--input", "-", input=json.dumps(dict(title=e["title"], body=e["body"], head=f"jjoshua2:{e['branch']}", base="main"))))["html_url"], flush=True); time.sleep(1)
def rows(f): return json.loads(re.search(r'E = json\.loads\(r"""(.*?)"""\)', open(f).read(), re.S)[1])
def entries(src, n):
    f = fetch(*src); E = rows(f); assert len(E) == n; TITLES.update(e["title"] for e in E)
    P = child(sys.executable, f, name, "--open", *(["--dry"] if dry else []))
    if dry: assert P == [{k: e[k] for k in ("branch", "title", "body")} for e in E]; [pull(e) for e in P]
def holds(e):
    """True if the branch holds the state of the text: the one with the given entry point, or with the energy that the text gives."""
    try: t = file(e["branch"], e["meta"])
    except subprocess.CalledProcessError: return False      # the new folder is not on the branch yet
    if "entry" in e: return f'entry_point: "{e["entry"]}' in t
    v = float(re.search(r"The state gives (-0\.\d+) ", e["body"])[1]); return abs(float(re.search(r"^energy_per_site: (\S+)", t, re.M)[1]) - v) < 6e-6
def u12(): X = json.loads(file(MINE, DIR + "/u12.json")); assert len(X["new"]) == NU12 and len(X["updates"]) == NUPD; return X
def hubbard12():
    """The new Hubbard entries at U = 12. Their branches are complete already."""
    bad = [e["branch"] for e in u12()["new"] if not (holds(e) and (pull(e) or True))]
    if bad: raise Stop("these branches do not hold the state that the text describes, so they were not opened: " + ", ".join(bad))
def update(E):
    """New titles and texts for live pull requests, each once its branch holds the new state."""
    bad = []
    for e in E():
        ok = holds(e)
        if dry: print(f"  would replace the title and text of #{e['pr']}: {e['title']}" + ("" if ok else "   (not yet: its branch still holds the old state)")); texts.append((f"#{e['pr']}: {e['title']}", e["body"].strip()))
        elif ok: print("  " + json.loads(gh("api", "-X", "PATCH", f"repos/{UP}/pulls/{e['pr']}", "--input", "-", input=json.dumps(dict(title=e["title"], body=e["body"]))))["html_url"], flush=True)
        else: bad.append(f"#{e['pr']}")
    if bad: raise Stop("the branches of " + ", ".join(bad) + " still hold the old states, so those pages were left as they are")
def cubes():
    """New titles and texts for live 3D cube entries. A page changes only if its branch holds the prepared commit; the others are named and left alone."""
    E = json.loads(file(MINE, DIR + "/cube-update-pages.json")); assert len(E) == 11; left = []
    for e in E:
        p = subprocess.run(["gh", "api", f"repos/{R}/compare/{e['new_head']}...{e['branch']}", "--jq", ".status"], text=True, capture_output=True); ok = p.stdout.strip() in ("identical", "ahead")
        if p.returncode and not re.search(r"HTTP 4(04|22)", p.stderr + p.stdout): raise Stop(f"the branch of #{e['pr']} could not be read: {p.stderr.strip()[:200]}")
        if dry: print(f"  would replace the title and text of #{e['pr']}: {e['title']}" + ("" if ok else "   (not now: its branch does not hold the new state, so it would be skipped)")); texts.append((f"#{e['pr']}: {e['title']}", e["body"].strip()))
        elif ok: print("  " + json.loads(gh("api", "-X", "PATCH", f"repos/{UP}/pulls/{e['pr']}", "--input", "-", input=json.dumps(dict(title=e["title"], body=e["body"]))))["html_url"], flush=True)
        else: left.append(f"#{e['pr']}")
    if left and not dry: print("  skipped, because their branches do not hold the new states: " + ", ".join(left), flush=True)
    return left if not dry else None
def clean(tag, names):
    """Remove leftovers of an interrupted upload: files of ours in that release that never arrived whole. GitHub keeps their name reserved, and a later run would take them for finished."""
    p = subprocess.run(["gh", "api", f"repos/{A}/releases/tags/{tag}"], text=True, capture_output=True)
    if p.returncode: return      # no such release yet
    for a in json.loads(p.stdout)["assets"]:
        if a["name"] in names and a["state"] != "uploaded": gh("api", "-X", "DELETE", f"repos/{A}/releases/assets/{a['id']}"); print(f"  removed the unfinished upload of {a['name']}", flush=True)
def arrived(urls):
    bad = [u.rsplit("/", 1)[1] for u in urls if not there(u)]
    if bad: raise Stop("these files are not public yet: " + ", ".join(bad))
def chains():
    """The nine hydrogen chains, with their own script: it unpacks and uploads the parameter files, fills in the name and opens the pull requests."""
    X = json.loads(file(HC, "hchain-mps/entries.json")); assert len(X) == 9; d = W + "/hchain"; git = lambda *c: subprocess.run(["git", "-C", d, *c], check=True)
    if not os.path.isdir(d + "/.git"): subprocess.run(["git", "init", "-q", d], check=True); git("remote", "add", "origin", f"https://github.com/{R}")
    git("sparse-checkout", "set", "--no-cone", "/hchain-mps/"); git("fetch", "-q", "--depth", "1", "--filter=blob:none", "origin", HC); git("checkout", "-q", "--force", "--detach", HC)
    if not dry: clean("v2026.12-hchain-dmrg", [e["asset"] for e in X.values()])
    child(sys.executable, d + "/hchain-mps/finish.py", name, *(["--dry"] if dry else []), cwd=d)
    if not dry: arrived(f"https://github.com/{A}/releases/download/v2026.12-hchain-dmrg/{e['asset']}" for e in X.values())
    if dry:
        for e in X.values():
            print(f"  would upload {e['asset']} to the release v2026.12-hchain-dmrg of jjoshua2/qmbl-artifacts" if not there(f"https://github.com/jjoshua2/qmbl-artifacts/releases/download/v2026.12-hchain-dmrg/{e['asset']}") else f"  {e['asset']} is uploaded already")
            if 'ai_model: "FILL IN"' in file(e["branch"], e["metadata"]): print("  would change", e["branch"], e["metadata"])
            pull(e)
def j1j2():
    """Five J1-J2 entries, with their own script: it builds the state files from the packed blocks, checks and uploads them, and fills in the name."""
    X = json.loads(file(J1, "entries.json")); E = [X[k] for k in JE]; need = [e for e in E if not there(e["url"])]
    if dry:
        for e in E:
            print(f"  would build {e['asset']} and upload it to the release v2026.12-j1j2-su2-dmrg of {A}" if e in need else f"  {e['asset']} is uploaded already")
            if 'ai_model: "FILL IN"' in file(e["branch"], e["metadata"]): print("  would change", e["branch"], e["metadata"])
            pull(parse(e["pr"]))
        return
    clean("v2026.12-j1j2-su2-dmrg", [e["asset"] for e in E]); d = f"{W}/j1j2"; py = sys.executable
    if need:      # build and upload what is missing; the packed states of the other entries are not fetched
        if shutil.disk_usage(W).free < 4.5e9: raise Stop(f"this step needs 4.5 GB of free disk, and {shutil.disk_usage(W).free / 1e9:.1f} GB are free here")
        py = W + "/venv/bin/python"; run = lambda *c: subprocess.run(c, check=True); git = lambda *c: run("git", "-C", d, *c)
        if not os.path.isdir(d + "/.git"): run("git", "init", "-q", d); git("remote", "add", "origin", f"https://github.com/{R}")
        git("sparse-checkout", "set", "--no-cone", "/finish.py", "/build.py", "/entries.json", *(f"/packed/{e['packed']}/" for e in need))
        git("fetch", "-q", "--depth", "1", "--filter=blob:none", "origin", J1); git("checkout", "-q", "--force", "--detach", J1)
        if not os.path.exists(W + "/venv/bin/pip"): run(sys.executable, "-m", "venv", W + "/venv")
        run(W + "/venv/bin/pip", "install", "-q", "--disable-pip-version-check", "numpy", "h5py==3.16.0")
    else:      # the state files are up: only the names are left, which needs no packages
        os.makedirs(d, exist_ok=True); [open(f"{d}/{f}", "w").write(file(J1, f)) for f in ("finish.py", "entries.json")]
    P = child(py, d + "/finish.py", name, *JE, cwd=d); assert len(P) == len(JE); arrived(e["url"] for e in E); [pull(e) for e in P]
def exists(b): return not subprocess.run(["gh", "api", f"repos/{R}/branches/{b}"], capture_output=True).returncode
def hubbard48():
    """The 6x48 Hubbard entry, once its branch is on GitHub with the state that the text describes."""
    title, body = file(MINE, DIR + "/hubbard-6x48.md").split("\n\n", 1); b, m = H48; e = re.search(r"Energy (-0\.\d+) ", body)[1]; up = exists(b)
    if dry:
        pull(dict(branch=b, title=title, body=body.strip()))
        if not up: print("  (not yet: its branch is not on GitHub, and until it is there this step stops)"); return
    if not up: raise Stop(f"the branch {b} is not on GitHub yet, so this entry was not opened")
    if f"energy_per_site: {e}\n" not in file(b, m): raise Stop(f"the branch {b} does not hold the state that the text describes, so this entry was not opened")
    if not dry: pull(dict(branch=b, title=title, body=body.strip()))
def page220():
    """The new title and description of #220, once its branch holds the GPU version that they describe."""
    title, body = file(MINE, DIR + "/page-220.md").split("\n\n", 1); body = body.strip(); b, m = P220
    if dry: print(f"  would replace the title and text of #220: {title}"); texts.append(("#220: " + title, body))
    if not re.search(r'entry_point: "[^"]*entry/8x48-gpu/', file(b, m)):
        if dry: print("  (not yet: its branch does not hold the GPU version, and until it does this step stops)"); return
        raise Stop("the branch of #220 does not hold the GPU version yet, so its page was left as it is")
    if not dry: print("  " + json.loads(gh("api", "-X", "PATCH", f"repos/{UP}/pulls/220", "--input", "-", input=json.dumps(dict(title=title, body=body))))["html_url"], flush=True)
def verifier():
    """One commit on a new branch of the verifier fork, made from the prepared patch, and its pull request."""
    title, body = file(MINE, DIR + "/verifier-burn-in/text.md").split("\n\n", 1); d = W + "/verifier"; shutil.rmtree(d, ignore_errors=True)
    raw = lambda p: subprocess.run(["gh", "api", f"repos/{V}/contents/{p}?ref={VBASE}", "-H", "Accept: application/vnd.github.raw"], check=True, stdout=subprocess.PIPE).stdout
    for p in VSHA: os.makedirs(os.path.dirname(f"{d}/{p}"), exist_ok=True); open(f"{d}/{p}", "wb").write(raw(p))
    subprocess.run(["git", "init", "-q", d], check=True); open(d + "/p.patch", "w").write(file(MINE, DIR + "/verifier-burn-in/burn-in-low-density.patch")); subprocess.run(["git", "-C", d, "apply", "p.patch"], check=True)
    for p, h in VSHA.items():
        if hashlib.sha256(open(f"{d}/{p}", "rb").read()).hexdigest() != h: raise Stop(f"{p} is not the tested file")
    print("  the patch gives the three tested files", flush=True)
    if dry: print(f"  would make the branch {VBR} on {V}, one commit on {VBASE[:8]}, files {', '.join(VSHA)}"); print(f"  would open a pull request on {VUP}: {title}"); texts.append((f"{VUP}: {title}", body)); return
    have = json.loads(gh("api", f"repos/{VUP}/pulls?state=all&head=jjoshua2:{VBR}"))
    if have: print(f"  {have[0]['html_url']} (already there, {have[0]['state']})", flush=True); return
    if subprocess.run(["gh", "api", f"repos/{V}/git/ref/heads/{VBR}"], capture_output=True).returncode:
        post = lambda p, **k: json.loads(gh("api", f"repos/{V}/git/{p}", "--input", "-", input=json.dumps(k)))["sha" if p != "refs" else "ref"]
        base = json.loads(gh("api", f"repos/{V}/git/commits/{VBASE}"))["tree"]["sha"]; tree = post("trees", base_tree=base, tree=[dict(path=p, mode="100644", type="blob", content=open(f"{d}/{p}").read()) for p in VSHA])
        new = post("commits", message=file(MINE, DIR + "/verifier-burn-in/message.txt"), tree=tree, parents=[VBASE])
        for p in VSHA:
            if hashlib.sha256(subprocess.run(["gh", "api", f"repos/{V}/contents/{p}?ref={new}", "-H", "Accept: application/vnd.github.raw"], check=True, stdout=subprocess.PIPE).stdout).hexdigest() != VSHA[p]: raise Stop(f"{p} arrived changed, so no branch was made")
        post("refs", ref=f"refs/heads/{VBR}", sha=new)
    print("  " + json.loads(gh("api", f"repos/{VUP}/pulls", "--input", "-", input=json.dumps(dict(title=title, body=body, head=f"jjoshua2:{VBR}", base="main"))))["html_url"], flush=True)
def agents():
    """One identical agents.json on every branch, so that the pull requests do not clash with each other."""
    B = [e["branch"] for e in rows(fetch(*FCC))] + [e["branch"] for e in u12()["new"]] + [e["branch"] for e in json.loads(file(HC, "hchain-mps/entries.json")).values()] + [X[k]["branch"] for X in [json.loads(file(J1, "entries.json"))] for k in JE] + [H48[0]]; assert len(B) == len(set(B)) == NFCC + NU12 + 10 + len(JE); bad = []; total = len(B)
    if not exists(H48[0]): B.remove(H48[0]); (print(f"  ({H48[0]} is not on GitHub yet)") if dry else bad.append(H48[0] + " (not on GitHub yet)"))
    t = shared(gh("api", f"repos/{UP}/contents/agents.json?ref=main", "-H", "Accept: application/vnd.github.raw"), NAMES)
    print("  sha256", hashlib.sha256(t.encode()).hexdigest()); n = 0
    for b in B:
        f = json.loads(gh("api", f"repos/{R}/contents/agents.json?ref={b}"))
        if base64.b64decode(f["content"]).decode() == t: continue
        if dry: print("  would change", b, "agents.json"); continue
        try: gh("api", "-X", "PUT", f"repos/{R}/contents/agents.json", "--input", "-", input=json.dumps(dict(message="agents.json: one list for all our entries", content=base64.b64encode(t.encode()).decode(), sha=f["sha"], branch=b))); n += 1
        except subprocess.CalledProcessError: bad.append(b)
    if dry: texts.append(("agents.json, the same file on all entry branches", "```json\n" + t + "\n```"))
    else: print(f"  the same file is on {total - len(bad)} of {total} branches ({n} changed)", flush=True)
    if bad: raise Stop("missing on " + ", ".join(bad))
def there(url):
    try: return urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60).status == 200
    except urllib.error.HTTPError as e:
        if e.code == 404: return False
        raise
STEPS = [("agents", (MINE, ""), "One shared agents.json on all entry branches", agents), ("fcc", FCC, f"{NFCC} electron gas entries, fcc cell", lambda: entries(FCC, NFCC)), ("u12", (MINE, ""), f"{NU12} Hubbard entries, U = 12", hubbard12), ("update", (MINE, ""), "New titles and texts of #197 to #203", lambda: update(lambda: u12()["updates"])), ("update48", (MINE, ""), "New titles and texts of #221 and #222", lambda: update(lambda: json.loads(file(MINE, DIR + "/pages-221-222.json")))), ("cubes", (MINE, ""), "New titles and texts of 11 electron gas entries, 3D cube (only those whose branch was updated)", cubes), ("hchain", (HC, ""), "9 hydrogen chain entries (uploads the parameter files first)", chains), ("j1j2", (J1, ""), "5 J1-J2 entries, 8x8 and 10x10 (builds and uploads the state files first)", j1j2), ("hubbard48", (MINE, ""), "1 Hubbard entry, 6x48", hubbard48), ("page220", (MINE, ""), "New title and description of #220", page220), ("verifier", (MINE, ""), "Verifier: a longer burn-in for the electron gas at low density", verifier)]
if __name__ == "__main__":
    dry = "--dry" in sys.argv; args = [a for a in sys.argv[1:] if a not in ("--dry", "--no-verifier")]; STEPS = [x for x in STEPS if x[0] != "verifier" or "--no-verifier" not in sys.argv]
    if len(args) != 1 or args[0].startswith("-") or args[0].strip() in ("", "AI MODEL NAME", "FILL IN"): sys.exit('Usage: python3 publish_batch2.py "AI MODEL NAME" [--no-verifier] [--dry]   with the real name and version of the model between the quotes. Nothing was changed.')
    name = args[0].strip(); bad = []
    if name not in NAMES["models"]: sys.exit(f'Nothing was changed. "{name}" is not one of the names in the shared agents.json. Give one name, exactly as in the list: ' + "; ".join(NAMES["models"]))
    if not sys.platform.startswith("linux"): bad.append("run it on Linux or WSL")
    if sys.version_info < (3, 11): bad.append("it needs Python 3.11 or later")
    if not (shutil.which("git") and shutil.which("gh")): bad.append("git and gh must be installed")
    elif subprocess.run(["gh", "api", "user", "--jq", ".login"], text=True, capture_output=True).stdout.strip() != "jjoshua2" and not dry: bad.append("gh must be signed in as jjoshua2 (gh auth login)")
    if shutil.disk_usage(".").free < 1e9: bad.append("it needs 4.5 GB of free disk")
    if bad: sys.exit("Nothing was changed. Before it can start: " + "; ".join(bad) + ".")
    os.makedirs(W, exist_ok=True); log = W + "/done.json"; done = json.load(open(log)) if os.path.exists(log) else []; failed = []; skipped = []
    for i, (key, src, what, do) in enumerate(STEPS, 1):
        key += "@" + src[0]      # a finished step counts only for the same commit of its script
        if key in done and not dry: print(f"\n{i}/{len(STEPS)} {what}: finished earlier"); continue
        print(f"\n{i}/{len(STEPS)} {what}", flush=True)
        try: left = do()
        except Exception as e:
            why = str(e) if isinstance(e, Stop) else f"{type(e).__name__} {e}" if not isinstance(e, subprocess.CalledProcessError) else f"this call failed: {' '.join(map(str, e.cmd))[:200]}"
            failed.append(f"{i}/{len(STEPS)} {what}: {why}"); print(f"  THIS STEP FAILED: {why}\n  Going on with the next one.", flush=True); continue
        if left: skipped += left; continue      # looked at again in the next run
        if not dry: done.append(key); json.dump(done, open(log, "w"))
    if dry: open(W + "/texts.md", "w").write("".join(f"# {t}\n\n{b}\n\n---\n\n" for t, b in texts)); print(f"\nPractice run: nothing was changed. The {len(texts)} public texts are in {W}/texts.md")
    if skipped: print("\nLeft as they are, because their branches do not hold the new states: " + ", ".join(skipped) + ". This is fine for entries you did not say yes to.")
    if failed: sys.exit("\nFAILED STEPS:\n" + "\n".join(failed) + "\nAll other steps are finished. Run the same command again: it does only what is missing. If the lines above mention a rate limit, wait an hour first. If it fails again, send Claude these lines.")
    if not dry: print("\nAll steps are finished.")
