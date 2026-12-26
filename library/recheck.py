"""Recheck an archived QMBL checkpoint from the research-index audit."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import urllib.parse
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "audit" / "checkpoints.csv"


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check(p, sha):
    if len(sha) != 64 or digest(p) != sha:
        raise ValueError(f"SHA-256 mismatch or missing pin for {p}")
    return p.resolve()


def materialize(cache, name, source, sha):
    p = cache / name
    if not p.exists():
        prefix = "https://raw.githubusercontent.com/"
        if not source.startswith((prefix + "jjoshua2/open-problems/",
                                  prefix + "quantum-many-body-leaderboard/quantum-many-body-leaderboard/")):
            raise ValueError(f"Unexpected repository for {name}")
        cache.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            t = Path(tmp) / name
            print(f"Fetching {source}", file=sys.stderr)
            with urllib.request.urlopen(source, timeout=180) as f:
                t.write_bytes(f.read())
            check(t, sha)
            t.replace(p)
    return check(p, sha)


def inputs(row, cache, checkout=None):
    if row["framework"] == "python":
        if checkout is None:
            raise ValueError("This host state compiles helper files. Supply --checkout pointing to a clean "
                             "open-problems worktree at " + row["code_commit"])
        def git(*args):
            return subprocess.check_output(["git", "-C", str(checkout), *args], text=True).strip()
        if git("rev-parse", "HEAD") != row["code_commit"] or git("status", "--porcelain"):
            raise ValueError("Host state requires a clean pinned source checkout")
        state = check(checkout / row["code_path"], row["state_sha256"])
    else:
        state = materialize(cache, "state.py", row["code_url"], row["state_sha256"])
    url = row["weights_url"]
    prefix = "https://raw.githubusercontent.com/jjoshua2/open-problems/" + row["code_commit"] + "/"
    if row["framework"] == "python" and url.startswith(prefix):
        params = check(checkout / url[len(prefix):], row["weights_sha256"])
    else:
        suffix = Path(urllib.parse.urlparse(url).path).suffix
        params = materialize(cache, "params" + suffix, url, row["weights_sha256"])
    inst = materialize(cache, "instance.json", row["instance_url"], row["instance_sha256"])
    if json.loads(inst.read_text())["instance_id"] != row["instance"]:
        raise ValueError("Wrong instance")
    return ["--instance-file", str(inst), "--state", f"{row['framework']}:{state}:{row['entry']}",
            "--params", str(params)]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("pr", type=int)
    ap.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "qmbl-rechecks")
    ap.add_argument("--checkout", type=Path, help="pinned worktree for compiled Python host states only")
    ap.add_argument("--dir", type=Path, help="new pair directory")
    ap.add_argument("--prepare", action="store_true", help="check inputs and print the cache directory, then stop")
    ap.add_argument("--seeds", type=int, nargs=2)
    ap.add_argument("--max-hours", type=float, default=4)
    a = ap.parse_args(argv)
    with TABLE.open(newline="") as f:
        candidates = [r for r in csv.DictReader(f) if r["pr"] == str(a.pr)]
    if len(candidates) != 1:
        ap.error("Expected one archived checkpoint for this PR. See audit/checkpoints.csv.")
    if not a.prepare and not a.dir:
        ap.error("Supply a new --dir or use --prepare")
    row = candidates[0]
    cache = a.cache / str(a.pr) / row["weights_sha256"]
    print(f"Archived PR #{a.pr}, {row['instance']}, checkpoint {row['weights_sha256']}", file=sys.stderr)
    try:
        args = inputs(row, cache, a.checkout)
    except (ValueError, OSError, subprocess.CalledProcessError) as e:
        ap.error(str(e))
    if a.prepare:
        print(cache.resolve())
        return 0
    cmd = [sys.executable, str(ROOT / "verify.py"), "pair", *args, "--dir", str(a.dir),
           "--max-hours", str(a.max_hours)]
    if row["framework"] == "python":
        cmd.extend(["--chunk-size", "8192", "--host-chunk", "65536"])
    if a.seeds is not None:
        cmd.extend(["--seeds", *map(str, a.seeds)])
    return subprocess.call(cmd)


if __name__ == "__main__":
    sys.exit(main())
