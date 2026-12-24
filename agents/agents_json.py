#!/usr/bin/env python3
"""One agents.json for all our leaderboard entries, and a way to clear merge conflicts in it.

    python3 agents_json.py make --out PATH/agents.json     write the shared file
    python3 agents_json.py clear                           show what a repair would do (changes nothing)
    python3 agents_json.py clear --push                    do it (needs M's word, see README.md)

make   the leaderboard's current agents.json, plus every name in sources.txt that it lacks, sorted.
clear  for each open pull request of ours that conflicts with the leaderboard's main in agents.json only:
       merges main into its branch with the shared file. Pull requests without a conflict are not touched,
       because a new commit sends an entry to the back of the queue. Never force-pushes.
Needs git 2.38 or later and Python 3.8 or later. No other packages.
"""
import argparse, hashlib, json, os, pathlib, re, subprocess, sys, tempfile

HERE = pathlib.Path(__file__).resolve().parent
UP = os.environ.get("AGENTS_UPSTREAM", "https://github.com/quantum-many-body-leaderboard/open-problems")
FORK = os.environ.get("AGENTS_FORK", "https://github.com/jjoshua2/open-problems")
KINDS = ("models", "harnesses")
G = None


def git(*a, ok=False, env=None, text=True):
    r = subprocess.run(["git", "-C", str(G), *a], capture_output=True, text=text, env={**os.environ, **(env or {})})
    if r.returncode and not ok:
        sys.exit(f"git {' '.join(a[:3])} failed:\n{r.stderr if text else r.stderr.decode()}")
    return r if ok else r.stdout


def sources():
    out = []
    for line in (HERE / "sources.txt").read_text().splitlines():
        if line.strip() and not line.startswith("#"):
            out.append(line.split()[1])
    return out


def extra_names():
    """Names used in the agents.json files at the commits in sources.txt."""
    names = {k: set() for k in KINDS}
    for commit in sources():
        d = json.loads(git("show", f"{commit}:agents.json"))
        for k in KINDS:
            names[k] |= set(d[k])
    return names


def shared(text, names):
    """text (an agents.json) with the missing names added after its last entry; its own lines stay as they are."""
    have = json.loads(text)
    for k in KINDS:
        new = sorted(names[k] - set(have[k]), key=lambda s: (s.lower(), s))
        if not new:
            continue
        m = re.search(r'("%s": \{\n.*?)(\n  \})' % k, text, re.S)
        if not m:
            sys.exit(f"agents.json: can't find the {k} block, its layout has changed")
        text = text[:m.end(1)] + "".join(",\n    " + json.dumps(n, ensure_ascii=False) + ": []" for n in new) + text[m.start(2):]
    got = json.loads(text)
    assert all(names[k] | set(have[k]) == set(got[k]) for k in KINDS)
    assert all(got[k][n] == have[k][n] for k in KINDS for n in have[k])
    return text


def fetch(prs):
    if not (G / "HEAD").exists():
        G.mkdir(parents=True, exist_ok=True)
        git("init", "-q", "--bare")
    git("fetch", "-q", "--no-tags", UP, "+refs/heads/main:refs/up/main")
    if prs:
        git("fetch", "-q", "--no-tags", "--prune", UP, "+refs/pull/*/head:refs/up/head/*")
    for c in sources():
        if git("cat-file", "-e", c + "^{commit}", ok=True).returncode:
            git("fetch", "-q", "--no-tags", UP, c)


def refs(prefix):
    out = {}
    for line in git("for-each-ref", "--format=%(objectname) %(refname)", prefix).splitlines():
        sha, name = line.split(" ", 1)
        out[name[len(prefix) + 1:]] = sha
    return out


def lsremote(url, pattern):
    r = subprocess.run(["git", "ls-remote", url, pattern], capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"git ls-remote {url} failed:\n{r.stderr}")
    return [l.split("\t") for l in r.stdout.splitlines()]


def clear(a):
    main = git("rev-parse", "refs/up/main").strip()
    new = shared(git("show", f"{main}:agents.json"), extra_names())
    blob = subprocess.run(["git", "-C", str(G), "hash-object", "-w", "--stdin"], input=new.encode(), capture_output=True, check=True).stdout.decode().strip()
    by_sha = {}
    for sha, name in lsremote(FORK, "refs/heads/*"):
        by_sha.setdefault(sha, []).append(name[len("refs/heads/"):])
    # GitHub keeps refs/pull/N/merge for open pull requests; without one the pull request is closed, or can't be told.
    live = {name.split("/")[2] for sha, name in lsremote(UP, "refs/pull/*/merge")}
    clean, other, todo, unknown = [], [], [], []
    for n, head in sorted(refs("refs/up/head").items(), key=lambda x: int(x[0])):
        if a.pr and n not in a.pr:
            continue
        if head not in by_sha or not git("merge-base", "--is-ancestor", head, main, ok=True).returncode:
            continue                                                    # not from our fork, or already merged
        base = git("merge-base", main, head).strip()
        if not any("_jjoshua2_" in f for f in git("diff", "--name-only", base, head, "--", "submissions").split()):
            continue
        r = git("merge-tree", "--write-tree", "--name-only", "--no-messages", main, head, ok=True)
        if r.returncode == 0:
            clean.append(n)
            continue
        if r.returncode != 1:
            sys.exit(f"#{n}: git merge-tree failed\n{r.stderr}")
        tree, *files = r.stdout.split()
        if n not in live and not a.pr:
            unknown.append(n)
        elif set(files) != {"agents.json"}:
            other.append((n, files))
        else:
            todo.append((n, head, tree, by_sha[head]))
    print(f"leaderboard main {main[:9]}; {len(clean)} of our pull requests merge cleanly and are left alone")
    if unknown:
        print("conflict, but no sign on GitHub that they are open (add --pr N to include one):", " ".join("#" + n for n in unknown))
    for n, files in other:
        print(f"#{n}: conflicts in {', '.join(files)}, needs a person")
    done = 0
    for n, head, tree, branches in todo:
        if len(branches) > 1:
            branches = [b for b in branches if b.startswith("submit-")] or branches
        if len(branches) != 1:
            print(f"#{n}: more than one branch has this commit ({', '.join(branches)}), skipped")
            continue
        own = json.loads(git("show", f"{head}:agents.json"))
        lost = [x for k in KINDS for x in own[k] if x not in json.loads(new)[k]]
        if lost:
            print(f"#{n}: uses names the shared file lacks ({', '.join(lost)}); add its commit to sources.txt first")
            continue
        with tempfile.TemporaryDirectory() as t:
            env = {"GIT_INDEX_FILE": t + "/index"}
            git("read-tree", tree, env=env)
            git("update-index", "--cacheinfo", f"100644,{blob},agents.json", env=env)
            fixed = git("write-tree", env=env).strip()
        c = git("commit-tree", fixed, "-p", head, "-p", main, "-m", "Merge main; use the shared agents.json").strip()
        # what the pull request changes apart from agents.json must stay exactly the same
        base = git("merge-base", main, head).strip()
        q = ["--", ".", ":!agents.json"]
        same = git("diff", "--no-ext-diff", "--full-index", "--binary", base, head, *q) == git("diff", "--no-ext-diff", "--full-index", "--binary", main, c, *q)
        if not same:
            print(f"#{n}: the entry's own files would change, skipped")
            continue
        if a.push:
            r = git("push", "-q", FORK, f"{c}:refs/heads/{branches[0]}", ok=True)
            print(f"#{n}: " + (f"pushed {c[:9]} to {branches[0]}" if r.returncode == 0 else "push refused, branch left as it was: " + r.stderr.strip()[-200:]))
            done += r.returncode == 0
        else:
            print(f"#{n}: would push one merge commit to {branches[0]}")
            done += 1
    print(f"{done} of {len(todo)} conflicting pull requests {'repaired' if a.push else 'can be repaired; nothing was changed'}")


def main():
    global G
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--work", default=str(pathlib.Path.home() / ".cache" / "agents-json.git"), help="folder for the tool's own copy of the repositories")
    s = p.add_subparsers(dest="cmd", required=True)
    m = s.add_parser("make")
    m.add_argument("--out", required=True)
    c = s.add_parser("clear")
    c.add_argument("--push", action="store_true")
    c.add_argument("--pr", action="append", default=[], help="only this pull request (repeatable)")
    a = p.parse_args()
    G = pathlib.Path(a.work).resolve()
    fetch(a.cmd == "clear")
    if a.cmd == "make":
        text = shared(git("show", "refs/up/main:agents.json"), extra_names())
        pathlib.Path(a.out).write_bytes(text.encode())
        print("sha256", hashlib.sha256(text.encode()).hexdigest())
    else:
        clear(a)


main()
