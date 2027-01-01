"""Open one pull request at QMBL's verifier: phonons and bosons. Run by jjoshua2, with gh signed in, on Linux or WSL.
Usage: python3 open_verifier_bosons.py [--dry]
It opens the pull request from jjoshua2's fork and changes nothing else. It asks nothing on the way. It can be run again: nothing is opened twice.
--dry opens nothing. It goes through every check, says which ones fail or can't be made, and saves the text to verifier-bosons.txt.
Needs git, gh and Python 3.9 or later."""
import hashlib, json, os, shutil, subprocess, sys
UP, FORK, OWNER = "quantum-many-body-leaderboard/verifier", "jjoshua2/verifier", "jjoshua2"
BRANCH, HEAD = "claude/boson-models-20270101", "f5f57b87d7bf205897f11900b1607fd666f9c0b8"      # what was tested
BASE = "d3af78f6beb71468b3fe7e0d35bf298802f002fc"                                              # QMBL's main that it was built on
TITLE = "Measure Holstein, Hubbard-Holstein and Bose-Hubbard instances"
TEXT = "repos/jjoshua2/open-problems/contents/research/heg3d-fcc/claude-q15/submit/verifier-bosons.md?ref=822059ba4ae9a83b16d3b8ad4584bc7b4ee1584b"
SHA256 = "782c6e3cb5e9dbf5c289a351a36194646cbe1f12415baeedac54a32f53553faa"


class Stop(Exception):
    pass


def run(*a, **k):
    try:
        p = subprocess.run(a, capture_output=True, timeout=120, env=dict(os.environ, GIT_TERMINAL_PROMPT="0"), **k)
    except subprocess.TimeoutExpired:
        raise Stop(f"{a[0]} gave no answer within two minutes") from None
    if p.returncode:
        raise Stop(f"this call failed: {' '.join(a)[:160]}\n  {(p.stderr or p.stdout).decode(errors='replace').strip()[:300]}")
    return p.stdout


def tip(repo, branch):
    """The commit of a branch on GitHub now."""
    out = run("git", "ls-remote", f"https://github.com/{repo}.git", f"refs/heads/{branch}").decode().split()
    return out[0] if out else "not there"


def signed_in():
    who = run("gh", "api", "user", "--jq", ".login").decode().strip()
    if who != OWNER:
        raise Stop(f"gh is signed in as {who}, not as {OWNER} (gh auth login)")
    return f"gh is signed in as {who}"


def text():
    t = run("gh", "api", TEXT, "-H", "Accept: application/vnd.github.raw")
    if hashlib.sha256(t).hexdigest() != SHA256:
        raise Stop("the description is not the one that was approved")
    found["body"] = t.decode()
    return "the description is the approved one"


def earlier():
    """A pull request from this branch, whatever became of it, ends the run."""
    P = json.loads(run("gh", "api", f"repos/{UP}/pulls?state=all&head={OWNER}:{BRANCH}"))
    P = [p for p in P if p["head"]["ref"] == BRANCH and p["user"]["login"] == OWNER]
    if P:
        p = min(P, key=lambda p: p["state"] != "open")
        found["there"] = f"{p['html_url']} (already there, {'merged' if p.get('merged_at') else p['state']})"
        return "there is one from this branch already: " + found["there"]
    return "no pull request from this branch yet"


def branch():
    now = tip(FORK, BRANCH)
    if now != HEAD:
        raise Stop(f"{BRANCH} on {FORK} is " + ("gone" if now == "not there" else f"at {now[:12]}") + f", not at the tested {HEAD[:12]}")
    return f"the branch is at the tested commit, {HEAD[:12]}"


def main_branch():
    now = tip(UP, "main")
    if now != BASE:
        raise Stop(f"QMBL's main has moved. It is at {now[:12]} now, and the pull request was built and tested on {BASE[:12]}. It has to be tested on the new one first")
    return f"QMBL's main is still at {BASE[:12]}"


def main():
    dry = sys.argv[1:] == ["--dry"]
    if sys.argv[1:] and not dry:
        sys.exit("Nothing was opened. Usage: python3 open_verifier_bosons.py [--dry]")
    if not (shutil.which("git") and shutil.which("gh")):
        sys.exit("Nothing was opened. git and gh must be installed.")
    bad = 0
    for check in (signed_in, earlier, text, branch, main_branch):
        try:
            print("ok:", check(), flush=True)
        except Stop as e:
            if not dry:
                sys.exit(f"Nothing was opened: {e}.")
            bad += 1
            print("NOT OK:", e, flush=True)
        if "there" in found and not dry:
            return
    if dry:
        if "body" in found:
            with open("verifier-bosons.txt", "w", encoding="utf-8") as f:
                f.write(f"{TITLE}\n\n{found['body']}\n")
        print(f"Practice run: nothing was opened. {bad} of 5 checks are not ok." if bad else "Practice run: nothing was opened. All 5 checks are ok.")
        print("It would do nothing more." if "there" in found else f"It would open: {TITLE}   ({OWNER}:{BRANCH} into main of {UP})")
        return
    ask = {"title": TITLE, "body": found["body"], "head": f"{OWNER}:{BRANCH}", "base": "main"}
    try:
        new = json.loads(run("gh", "api", "-X", "POST", f"repos/{UP}/pulls", "--input", "-", input=json.dumps(ask).encode()))
    except Stop as e:
        sys.exit(f"It probably did not open: {e}\nRun the same command again. If it opened after all, that run only prints its link.")
    print("Opened:", new["html_url"])
    if new["head"]["sha"] != HEAD:
        print(f"Take a look: it holds {new['head']['sha'][:12]}, not the tested {HEAD[:12]}.")


found = {}
if __name__ == "__main__":
    main()
