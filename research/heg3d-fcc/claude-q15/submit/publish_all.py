"""Run every prepared publishing step that waits on jjoshua2, one after the other. Run by jjoshua2, with gh signed in, on Linux or WSL.
Usage: python3 publish_all.py "AI MODEL NAME" [--dry]
--dry changes nothing anywhere online. It prints every write the real run would make, and saves the full public texts to publish-all-3/texts.md.
It asks nothing on the way. A step that fails is reported and the next one starts. It can be run again: finished steps are skipped, and nothing is opened twice.
Each step runs a script that was prepared earlier, fetched at a fixed commit. This file adds only the order, the checks and the opening of pull requests.
Needs git, gh, Python 3.11 or later with venv, and 6 GB of disk for building the J1-J2 files. Files go to the folder publish-all-3 in the current directory. Folders from earlier versions are not used."""
import base64, hashlib, json, os, re, shutil, subprocess, sys, time, urllib.error, urllib.parse as U, urllib.request
R = "jjoshua2/open-problems"; UP = "quantum-many-body-leaderboard/open-problems"; A = "jjoshua2/qmbl-artifacts"; W = os.path.abspath("publish-all-3")
J10 = "7da0714f2adccb0934b1efe0cfd1c959982ceae6"; J12 = "46ae58279fe13037044f0714fb3989f5e46c6242"
FCC = ("104ae189da6036234fc18ed17ddf6876f1139dd6", "research/heg3d-fcc/claude-q15/submit/finish_fcc_130_137.py")
CUBES = ("714d7815cb717f8195ade36185dfc4a169a69ed5", "research/heg3d-cubes/claude-q14/finish_heg3d_all.py")
ISING = ("bdc8b64b5a64314b453fd20cdc79e64882551e55", "research/tfising-dmrg/finish21.py"); PERIODIC = ("b38205c5e24dd3389927ae1e24e3bf0104af5f2f", "research/tfising-dmrg/finish16.py")
P89 = ("ae5f696fde6f97211303d0cdac8a8a0c1da414a4", "data/O-43/pr-89-page.md"); T89 = "Hchain 22 atoms, STO-6G: converged DMRG matrix product states (4 rows)"
H32 = dict(branch="submit-hubbard-6x32-two-body-response-20261224", meta="submissions/Hubbard/rectangular-6x32_192_P_84_8/2026-12-24_jjoshua2_propagator-two-body-response/metadata.yaml", title="Add Hubbard/rectangular-6x32_192_P_84_8 (propagator backflow with two-body response)", body="""**Instance:** Hubbard/rectangular-6x32_192_P_84_8
**System:** Propagator backflow with two-body response (Claude Code)
**AI involvement:** ai

Energy -0.758635 ± 0.000020 per site from two official-verifier runs with its burn-in fix. The best entry so far is our open #178, -0.754454 ± 0.000050.

- [x] The entry is a folder with `metadata.yaml`, `README.md` and the measurement log.
- [x] The code (at a fixed commit) and the checkpoint are public, and `checkpoint_sha256` matches the file.
- [x] The state loads in the verifier's environment, and the log holds the output of `op_verify.py logpsi-check`.
- [x] No earlier entry of the same system on this instance.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
""")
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
def ising(src, n):
    P = child(sys.executable, fetch(*src), name, *(["--dry"] if dry else [])); assert len(P) == n; [pull(e) for e in P]
def page89():
    f = fetch(*P89)
    if dry: print(f"  would replace the title and text of #89: {T89}"); texts.append(("#89: " + T89, open(f).read())); return
    print("  " + json.loads(gh("api", "-X", "PATCH", f"repos/{UP}/pulls/89", "--input", "-", input=json.dumps(dict(title=T89, body=open(f).read()))))["html_url"], flush=True)
def agents():
    """One identical agents.json on every branch, so that the pull requests do not clash with each other."""
    B = [(e["branch"], e["meta"]) for src in (FCC, CUBES) for e in rows(fetch(*src))] + [(H32["branch"], H32["meta"])]
    B += [(f"submit-tfising-441-h{h.replace('.', 'p')}-jastrow-filter", f"submissions/TFIsing/square_441_O_{h}/2026-12-24_jjoshua2_jastrow-filter/metadata.yaml") for h in "2 2.5 2.8 2.9 3 3.1 3.2 3.5".split()]
    B += [("submit-tfising-256-p-h3p05-jastrow-filter", "submissions/TFIsing/square_256_P_3.05/2026-12-24_jjoshua2_jastrow-filter/metadata.yaml")]
    B += [(e["branch"], e["metadata"]) for J, size in ((J10, "10x10"), (J12, "12x12")) for X in [json.loads(file(J, "entries.json"))] for e in (X[f"{size}-0.{k}"] for k in (6, 7, 8))]
    assert len(B) == len(set(B)) == 39; bad = []
    if subprocess.run(["gh", "api", f"repos/{R}/branches/{H32['branch']}"], capture_output=True).returncode: bad.append(H32["branch"] + " (not on GitHub)"); B.remove((H32["branch"], H32["meta"]))
    used = {re.search(r'^ai_model: "(.*)"$', file(b, m), re.M)[1] for b, m in B} - {"FILL IN"}
    t = shared(gh("api", f"repos/{UP}/contents/agents.json?ref=main", "-H", "Accept: application/vnd.github.raw"), dict(NAMES, models=NAMES["models"] + sorted(used | {name})))
    print("  sha256", hashlib.sha256(t.encode()).hexdigest()); n = 0
    for b, _ in B:
        f = json.loads(gh("api", f"repos/{R}/contents/agents.json?ref={b}"))
        if base64.b64decode(f["content"]).decode() == t: continue
        if dry: print("  would change", b, "agents.json"); continue
        try: gh("api", "-X", "PUT", f"repos/{R}/contents/agents.json", "--input", "-", input=json.dumps(dict(message="agents.json: one list for all our entries", content=base64.b64encode(t.encode()).decode(), sha=f["sha"], branch=b))); n += 1
        except subprocess.CalledProcessError: bad.append(b)
    if dry: texts.append(("agents.json, the same file on all 39 branches", "```json\n" + t + "\n```"))
    else: print(f"  the same file is on {len(B) - len([b for b, _ in B if b in bad])} of 39 branches ({n} changed)", flush=True)
    if bad: raise Stop("not written on " + ", ".join(bad))
def there(url):
    try: return urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60).status == 200
    except urllib.error.HTTPError as e:
        if e.code == 404: return False
        raise
def j1j2(J, size):
    JE = [f"{size}-0.{k}" for k in (6, 7, 8)]; X = json.loads(file(J, "entries.json")); E = [X[k] for k in JE]; need = [e for e in E if not there(e["url"])]
    if dry:
        for e in E:
            print(f"  would build {e['asset']} and upload it to the release v2026.12-j1j2-su2-dmrg of {A}" if e in need else f"  {e['asset']} is uploaded already")
            t = file(e["branch"], e["metadata"])
            if 'ai_model: "FILL IN"' in t: print("  would change", e["branch"], e["metadata"])
            pull(parse(e["pr"]))
        return
    d = f"{W}/j1j2-{size}"; py = sys.executable
    if need:      # build and upload what is missing; the packed states of the other sizes are not fetched
        if shutil.disk_usage(W).free < 6e9: raise Stop("this step needs 6 GB of free disk")
        py = W + "/venv/bin/python"; run = lambda *c: subprocess.run(c, check=True); git = lambda *c: run("git", "-C", d, *c)
        if not os.path.isdir(d + "/.git"): run("git", "init", "-q", d); git("remote", "add", "origin", f"https://github.com/{R}")
        git("sparse-checkout", "set", "--no-cone", "/finish.py", "/build.py", "/entries.json", *(f"/packed/{e['packed']}/" for e in need))
        git("fetch", "-q", "--depth", "1", "--filter=blob:none", "origin", J); git("checkout", "-q", "--force", "--detach", J)
        if not os.path.exists(W + "/venv/bin/pip"): run(sys.executable, "-m", "venv", W + "/venv")
        run(W + "/venv/bin/pip", "install", "-q", "--disable-pip-version-check", "numpy", "h5py==3.16.0")
    else:      # the state files are up: only the names are left, which needs no packages
        os.makedirs(d, exist_ok=True); [open(f"{d}/{f}", "w").write(file(J, f)) for f in ("finish.py", "entries.json")]
    P = child(py, d + "/finish.py", name, *JE, cwd=d); assert len(P) == 3; [pull(e) for e in P]
STEPS = [("agents", ("00b3e0c3", ""), "One shared agents.json on all 39 entry branches", agents),
         ("fcc", FCC, "14 electron gas entries, fcc cell, 130 and 137 electrons", lambda: entries(FCC, 14)), ("cubes", CUBES, "9 electron gas entries, 3D cube, 114, 162 and 246 electrons", lambda: entries(CUBES, 9)),
         ("ising21", ISING, "8 Ising entries, 21x21", lambda: ising(ISING, 8)), ("ising16", PERIODIC, "1 Ising entry, periodic 16x16", lambda: ising(PERIODIC, 1)), ("page89", P89, "Title and text of #89", page89),
         ("hubbard32", (H32["branch"], ""), "1 Hubbard entry, 6x32", lambda: pull(H32)), ("j1j2-10", (J10, ""), "3 J1-J2 entries, 10x10", lambda: j1j2(J10, "10x10")), ("j1j2-12", (J12, ""), "3 J1-J2 entries, 12x12 (builds and uploads the state files first)", lambda: j1j2(J12, "12x12"))]
if __name__ == "__main__":
    dry = "--dry" in sys.argv; args = [a for a in sys.argv[1:] if a != "--dry"]
    if len(args) != 1 or args[0].startswith("-") or args[0].strip() in ("", "AI MODEL NAME", "FILL IN"): sys.exit('Usage: python3 publish_all.py "AI MODEL NAME" [--dry]   with the real name and version of the model between the quotes. Nothing was changed.')
    name = args[0].strip(); bad = []
    if not sys.platform.startswith("linux"): bad.append("run it on Linux or WSL")
    if sys.version_info < (3, 11): bad.append("it needs Python 3.11 or later")
    try: import ensurepip, venv
    except ImportError: bad.append("Python's venv is missing (on Ubuntu: sudo apt install python3-venv)")
    if not (shutil.which("git") and shutil.which("gh")): bad.append("git and gh must be installed")
    elif subprocess.run(["gh", "api", "user", "--jq", ".login"], text=True, capture_output=True).stdout.strip() != "jjoshua2" and not dry: bad.append("gh must be signed in as jjoshua2 (gh auth login)")
    if bad: sys.exit("Nothing was changed. Before it can start: " + "; ".join(bad) + ".")
    os.makedirs(W, exist_ok=True); log = W + "/done.json"; done = json.load(open(log)) if os.path.exists(log) else []; failed = []
    for i, (key, src, what, do) in enumerate(STEPS, 1):
        key += "@" + src[0]      # a finished step counts only for the same commit of its script
        if key in done and not dry: print(f"\n{i}/{len(STEPS)} {what}: finished earlier"); continue
        print(f"\n{i}/{len(STEPS)} {what}", flush=True)
        try: do()
        except Exception as e:
            why = str(e) if isinstance(e, Stop) else f"{type(e).__name__} {e}" if not isinstance(e, subprocess.CalledProcessError) else f"this call failed: {' '.join(map(str, e.cmd))[:200]}"
            failed.append(f"{i}/{len(STEPS)} {what}: {why}"); print(f"  THIS STEP FAILED: {why}\n  Going on with the next one.", flush=True); continue
        if not dry: done.append(key); json.dump(done, open(log, "w"))
    if dry: open(W + "/texts.md", "w").write("".join(f"# {t}\n\n{b}\n\n---\n\n" for t, b in texts)); print(f"\nDry run: nothing was changed. The {len(texts)} public texts are in {W}/texts.md")
    if failed: sys.exit("\nFAILED STEPS:\n" + "\n".join(failed) + "\nAll other steps are finished. Run the same command again: it does only what is missing. If the lines above mention a rate limit, wait an hour first. If it fails again, send Claude these lines.")
    if not dry: print("\nAll steps are finished.")
