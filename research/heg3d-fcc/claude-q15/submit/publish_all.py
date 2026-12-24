"""Run every prepared publishing step that waits on jjoshua2, one after the other. Run by jjoshua2, with gh signed in, on Linux or WSL.
Usage: python3 publish_all.py "AI MODEL NAME" [--dry]
--dry changes nothing anywhere online. It prints every write the real run would make, and saves the full public texts to publish-all/texts.md.
It asks nothing on the way, stops with a message if a step fails, and can be run again: finished steps are skipped, and nothing is opened twice.
Each step runs a script that was prepared earlier, fetched at a fixed commit. This file adds only the order, the checks and the opening of pull requests.
Needs git, gh, Python 3.11 or later with venv, and 3 GB of disk if the J1-J2 files still have to be built. Files go to the folder publish-all in the current directory."""
import base64, json, os, re, shutil, subprocess, sys, time, urllib.error, urllib.parse as U, urllib.request
R = "jjoshua2/open-problems"; UP = "quantum-many-body-leaderboard/open-problems"; A = "jjoshua2/qmbl-artifacts"; W = os.path.abspath("publish-all")
U12 = "27baab4e413e4fbd3b5936572e97136819986652"; J = "7da0714f2adccb0934b1efe0cfd1c959982ceae6"
FCC = ("104ae189da6036234fc18ed17ddf6876f1139dd6", "research/heg3d-fcc/claude-q15/submit/finish_fcc_130_137.py")
OPEN = (U12, "research/hubbard-backflow/entry/finish_u12.py"); UPD = (U12, "research/hubbard-backflow/entry/update_u12.py")
ISING = ("bdc8b64b5a64314b453fd20cdc79e64882551e55", "research/tfising-dmrg/finish21.py")
P89 = ("ae5f696fde6f97211303d0cdac8a8a0c1da414a4", "data/O-43/pr-89-page.md"); T89 = "Hchain 22 atoms, STO-6G: converged DMRG matrix product states (4 rows)"
JE = ["10x10-0.6", "10x10-0.7", "10x10-0.8"]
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
def update():
    f = fetch(*UPD); child(sys.executable, f, *(["--dry"] if dry else []))
    if dry: [(print(f"  would replace the title and text of #{e['pr']}: {e['title']}"), texts.append((f"#{e['pr']}: {e['title']}", e["body"]))) for e in rows(f)]
def ising():
    P = child(sys.executable, fetch(*ISING), name, *(["--dry"] if dry else [])); assert len(P) == 8; [pull(e) for e in P]
def page89():
    f = fetch(*P89)
    if dry: print(f"  would replace the title and text of #89: {T89}"); texts.append(("#89: " + T89, open(f).read())); return
    print("  " + json.loads(gh("api", "-X", "PATCH", f"repos/{UP}/pulls/89", "--input", "-", input=json.dumps(dict(title=T89, body=open(f).read()))))["html_url"], flush=True)
def there(url):
    try: return urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60).status == 200
    except urllib.error.HTTPError as e:
        if e.code == 404: return False
        raise
def j1j2():
    X = json.loads(file(J, "entries.json")); E = [X[k] for k in JE]; need = [e["asset"] for e in E if not there(e["url"])]
    if dry:
        for e in E:
            print(f"  would build {e['asset']} and upload it to the release v2026.12-j1j2-su2-dmrg of {A} (made if it is not there)" if e["asset"] in need else f"  {e['asset']} is uploaded already")
            t = file(e["branch"], e["metadata"]); m = json.loads(file(e["branch"], "agents.json"))["models"]
            if 'ai_model: "FILL IN"' in t: print("  would change", e["branch"], e["metadata"])
            if name not in m: print("  would change", e["branch"], "agents.json")
            pull(parse(e["pr"]))
        return
    d = W + "/j1j2"
    if not need:      # the state files are up: only the names and the pull requests are left, which needs no packages
        os.makedirs(d, exist_ok=True); [open(f"{d}/{f}", "w").write(file(J, f)) for f in ("finish.py", "entries.json")]
        P = child(sys.executable, d + "/finish.py", name, *JE, cwd=d); assert len(P) == 3; [pull(e) for e in P]; return
    if shutil.disk_usage(W).free < 3e9: raise Stop("this step needs 3 GB of free disk")
    v = W + "/venv"; run = lambda *c: subprocess.run(c, check=True)
    if not os.path.isdir(d + "/.git"): run("git", "init", "-q", d)
    run("git", "-C", d, "fetch", "-q", "--depth", "1", f"https://github.com/{R}", J); run("git", "-C", d, "checkout", "-q", "--force", "--detach", J)
    if not os.path.exists(v + "/bin/pip"): run(sys.executable, "-m", "venv", v)
    run(v + "/bin/pip", "install", "-q", "numpy", "h5py==3.16.0")
    P = child(v + "/bin/python", d + "/finish.py", name, *JE, cwd=d); assert len(P) == 3; [pull(e) for e in P]
STEPS = [("fcc", "14 electron gas entries, fcc cell, 130 and 137 electrons", lambda: entries(FCC, 14)), ("u12", "13 Hubbard entries, U = 12", lambda: entries(OPEN, 13)), ("update", "Better states for #201, #202 and #203", update),
         ("ising", "8 Ising entries, 21x21", ising), ("page89", "Title and text of #89", page89), ("j1j2", "3 J1-J2 entries, 10x10 (builds and uploads the state files if they are not up yet)", j1j2)]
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
    os.makedirs(W, exist_ok=True); log = W + "/done.json"; done = json.load(open(log)) if os.path.exists(log) else []
    for i, (key, what, do) in enumerate(STEPS, 1):
        if key in done and not dry: print(f"\n{i}/{len(STEPS)} {what}: finished earlier"); continue
        print(f"\n{i}/{len(STEPS)} {what}", flush=True)
        try: do()
        except (Stop, subprocess.CalledProcessError, OSError, AssertionError, KeyError, ValueError) as e:
            why = str(e) if isinstance(e, Stop) else f"{type(e).__name__} {e}" if not isinstance(e, subprocess.CalledProcessError) else f"this call failed: {' '.join(map(str, e.cmd))[:200]}"
            sys.exit(f"\nSTOPPED at step {i} of {len(STEPS)}, {what}.\nReason: {why}\nThe steps before it are finished and the later ones have not started. Send Claude these lines, or run the same command again: it carries on from here. If the lines above mention a rate limit, wait an hour first.")
        if not dry: done.append(key); json.dump(done, open(log, "w"))
    if dry: open(W + "/texts.md", "w").write("".join(f"# {t}\n\n{b}\n\n---\n\n" for t, b in texts)); print(f"\nDry run: nothing was changed. The {len(texts)} public texts are in {W}/texts.md")
    else: print("\nAll steps are finished.")
