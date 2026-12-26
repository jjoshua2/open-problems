"""Use the bundled research scorer, or a pinned full checkout (including upstream)."""
from __future__ import annotations

import hashlib
from importlib import metadata
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
BUNDLE = HERE / "verifier"
UPSTREAM = "83528b6fd8fe40032b6ff8f5d33c30b8a3db42be"


def git(d, *args):
    return subprocess.check_output(["git", "-C", str(d), *args], text=True).strip()


def checkout(repo, sha):
    cache = Path(os.environ.get("QMBL_VERIFIER_CACHE", Path.home() / ".cache" / "qmbl-verifier"))
    cache.mkdir(parents=True, exist_ok=True)
    root = cache.resolve() / sha
    if not root.exists():
        print(f"Fetching {repo} at {sha}", file=sys.stderr)
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            stage = Path(tmp) / "scorer"
            stage.mkdir()
            git(stage, "init", "--quiet")
            git(stage, "fetch", "--quiet", "--depth=1", "--no-tags", f"https://github.com/{repo}.git", sha)
            git(stage, "checkout", "--detach", "--quiet", sha)
            try:
                stage.rename(root)
            except OSError:
                if not root.exists():  # another agent can populate this same immutable cache
                    raise
    if git(root, "rev-parse", "HEAD") != sha or git(root, "status", "--porcelain"):
        raise SystemExit(f"Cached checkout changed at {root}. Use a clean QMBL_VERIFIER_CACHE.")
    return root


def bundle_revision():
    try:
        files = json.loads((BUNDLE / "MANIFEST.json").read_text())
        for name, expected in files.items():
            if hashlib.sha256((BUNDLE / name).read_bytes()).hexdigest() != expected:
                raise SystemExit(f"Bundled {name} changed. Restore the tested snapshot before measuring.")
        for path in BUNDLE.rglob("*.py"):
            if path.relative_to(BUNDLE).as_posix() not in files:
                raise SystemExit(f"Unexpected module {path}. Keep experiments outside the verifier.")
        revision = (BUNDLE / "REVISION").read_text().strip()
        if "REVISION" not in files or not re.fullmatch("[0-9a-f]{40}", revision):
            raise SystemExit("Invalid verifier revision.")
        return revision
    except (OSError, ValueError) as exc:
        raise SystemExit(f"Incomplete verifier bundle. Restore research-index. {exc}") from exc


def needs_fixture(args):
    if "-h" in args or "--help" in args:
        return False
    if args[0] in ("lower-check", "lower-bind", "ed-gate"):
        return True
    for i, arg in enumerate(args):
        if arg.startswith("--instance-file="):
            name = arg.split("=", 1)[1]
        elif arg == "--instance-file" and i + 1 < len(args):
            name = args[i + 1]
        else:
            continue
        return json.loads(Path(name).read_text()).get("model") == "Impurity"
    return False


def check_upstream_environment(root):
    for line in (root / "requirements.txt").read_text().splitlines():
        spec = line.partition("#")[0].strip()
        if "==" not in spec:
            continue
        name, required = spec.split("==")
        try:
            installed = metadata.version(name)
        except metadata.PackageNotFoundError:
            installed = "missing"
        if required != installed:
            raise SystemExit(f"Upstream scoring needs {spec} (found {installed}). See VERIFICATION.md.")


def main(argv):
    args = list(argv)
    mode = args.pop(0) if args and args[0] in ("--upstream", "--full") else None
    revision = bundle_revision()
    if args == ["--pins"]:
        print(f"research-stable {revision}\nupstream {UPSTREAM}")
        return 0
    if not args or args[0] in ("--help", "-h"):
        print("python verify.py [--upstream | --full] COMMAND [arguments]\n"
              "  probe            research only, fixed-input checks before sampling\n"
              "  pair             two seeds, separate samplers and combine (pair -h for use)\n"
              "  --path           print selected verifier directory for installation\n"
              "  --pins           show both commit IDs without a fetch\n"
              "  other commands   passed unchanged to op_verify.py\n"
              "Default uses the bundled research code. --full also gets the test data.\n"
              "--upstream uses the untouched QMBL scorer. See VERIFICATION.md.")
        return 0
    upstream = mode == "--upstream"
    if upstream:
        root = checkout("quantum-many-body-leaderboard/verifier", UPSTREAM)
    elif mode == "--full" or needs_fixture(args):
        root = checkout("jjoshua2/verifier", revision)
    else:
        root = BUNDLE
    if args == ["--path"]:
        print(root)
        return 0
    if upstream and args[0] in ("score", "mps-score", "combine", "logpsi-check", "ed-gate"):
        if "-h" not in args and "--help" not in args:
            check_upstream_environment(root)
    if args[0] == "pair":
        sys.path.insert(0, str(BUNDLE))
        import run_pair
        return run_pair.main(args[1:], scorer=root, upstream=upstream)
    if args[0] == "score" and "-h" not in args and "--help" not in args:
        label = "local upstream" if upstream else "research"
        if upstream:
            print("For sampled lattices the pinned upstream environment can skip burn-in. "
                  "Recheck with research-stable before using that estimate.", file=sys.stderr)
        print(f"One {label} score. 'qualified' applies to the requested budget. "
              "Save the card with --out and report actual n_samples. Use pair for a full check.",
              file=sys.stderr)
    os.execv(sys.executable, [sys.executable, "-u", str(root / "op_verify.py"), *args])


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
