"""Regenerate the reviewed runtime snapshot from committed Git blobs, leaving local edits intact."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

BUNDLE = Path(__file__).resolve().parents[1] / "verifier"


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def export(repo, rev):
    sha = git(repo, "rev-parse", "--verify", rev + "^{commit}").decode().strip()
    names = git(repo, "ls-tree", "-r", "--name-only", sha).decode().splitlines()
    files = {"REVISION": (sha + "\n").encode()}
    for name in names:
        if (name in ("op_verify.py", "run_pair.py", "LICENSE", "RESEARCH.md", "DESIGN.md",
                     "MPS_FORMAT.md", "LOWER_BOUNDS.md", "SPIN_DIAGNOSTICS.md", ".gitignore")
                or name.startswith(("qrec_verify/", "adapters/"))
                or (name.startswith("requirements") and name.endswith(".txt"))):
            files[name] = git(repo, "show", f"{sha}:{name}")
    if "run_pair.py" not in files or "qrec_verify/research.py" not in files:
        raise SystemExit("Expected a tested research-stable commit")
    return files


def write(files, dest):
    manifest = dest / "MANIFEST.json"
    old = json.loads(manifest.read_text()) if manifest.exists() else {}
    for name in set(files) | set(old):
        path = dest / name
        if path.exists() and hashlib.sha256(path.read_bytes()).hexdigest() != old.get(name):
            raise SystemExit(f"Local change in {path}. Resolve it before syncing.")
    for name in old.keys() - files.keys():
        (dest / name).unlink(missing_ok=True)
    for name, content in files.items():
        path = dest / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
    hashes = {k: hashlib.sha256(v).hexdigest() for k, v in files.items()}
    manifest.write_text(json.dumps(hashes, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("repository", type=Path)
    ap.add_argument("revision")
    a = ap.parse_args()
    write(export(a.repository, a.revision), BUNDLE)
