"""Stage a fresh #634 pair on persistent private storage. Never submit, sample or resume here."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys

INDEX = Path(__file__).resolve().parents[2]
SOURCE = "f6b0b5d874c2d1c7f3eb075d57172647de68944b"
BASE = "research/x-j1j2-sq196-frust"
FILES = ("code/pair.cpp", "transfer/mix.cpp", "transfer/fused.hpp", "transfer/node.hpp")
ENTRY = ("instance.json", "native.py", "nodes.npz", "ref-57013.npz", "square.cpp", "state.npz")


def git(*args):
    return subprocess.check_output(["git", "-C", str(INDEX), *args])


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(root):
    if sys.flags.optimize or os.environ.get("PYTHONOPTIMIZE"):
        raise SystemExit("Preflight requires Python assertions")
    os.umask(0o077)
    root = root.resolve()
    if root.is_relative_to(INDEX):
        raise SystemExit("Choose a persistent private directory outside research-index")
    rev = git("rev-parse", "HEAD").decode().strip()
    if subprocess.call(["git", "-C", str(INDEX), "cat-file", "-e", SOURCE + "^{commit}"]):
        raise SystemExit("Fetch the frozen input first with git fetch --no-tags --depth=1 origin " + SOURCE)
    root.mkdir(mode=0o700, exist_ok=False)
    if root.stat().st_mode & 0o077:
        raise SystemExit("Storage does not support private directories")
    # Copy only committed files. No writable link to the checkout, no imported binary or prior results.
    entry = root / "transfer/entry"
    for name in (*FILES, *("transfer/entry/" + x for x in ENTRY)):
        dst = root / name
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_bytes(git("show", f"{SOURCE}:{BASE}/{name}"))
    frozen = root / "index"
    for path in git("ls-tree", "-r", "--name-only", rev, "verifier", "verify.py").decode().splitlines():
        dst = frozen / path
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_bytes(git("show", f"{rev}:{path}"))
    (root / "index_commit").write_text(rev + "\n")
    (root / "verifier_commit").write_bytes((frozen / "verifier/REVISION").read_bytes())
    (root / "read_progress.py").write_bytes(git("show", rev + ":audit/spin-634-fast-resume/read_progress.py"))
    env = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONPATH=str(frozen / "verifier"),
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1",
               OMP_NUM_THREADS="6", OMP_WAIT_POLICY="PASSIVE", JAX_ENABLE_X64="true")
    def check(log, *command):
        with (root / log).open("xb") as out:
            subprocess.run([sys.executable, *command], cwd=entry, env=env, stdout=out,
                           stderr=subprocess.STDOUT, check=True)
    check("pins.log", frozen / "verify.py", "--pins")
    check("preflight.log", "native.py", "--build")
    # The shared object is machine-specific. Freeze its new digest only after both parity checks.
    golden = git("show", rev + ":audit/spin-634-private-recovery/entry.sha256").decode()
    checks = []
    for line in golden.splitlines():
        want, name = line.split()
        got = digest(entry / name)
        if name != "square.so" and got != want:
            raise SystemExit(f"{name} differs from the frozen input")
        checks.append(f"{got}  {name}\n")
    check("logpsi.log", frozen / "verify.py", "logpsi-check", "--instance-file", "instance.json",
          "--state", "c:square.so", "--params", "square.dat", "--configs", "ref-57013.npz",
          "--host-chunk", "8192", "--chunk-size", "4096")
    (root / "entry.sha256").write_text("".join(checks))
    # Reuse the signed-state command and seed schedule. Pin this interpreter, even outside the venv.
    script = git("show", rev + ":audit/spin-634-private-recovery/run.sh").decode()
    setup, command = script.split("exec python -u ")
    setup = setup.replace('PATH="$run/deps/bin:$PATH" ', '').replace('cat $run/verifier_commit', 'cat "$run/verifier_commit"')
    setup = setup.replace('python "$INDEX/verify.py"', shlex.quote(sys.executable) + ' "$INDEX/verify.py"')
    setup = setup.replace('cd transfer/entry', '''sha256sum --quiet -c launch.sha256
if [[ (-e results || -e started) && ! -f results/first.json && ! -f results/first.json.progress.npz ]]; then
    echo "Missing first score and progress. Inspect this attempt before a new launch." >&2
    exit 4
fi
if [[ -e results/second.log && ! -f results/second.json && ! -f results/second.json.progress.npz ]]; then
    echo "Missing second score and progress. Inspect this attempt before a new launch." >&2
    exit 4
fi
cd transfer/entry''')
    script = (setup + 'if [[ ! -d "$run/results" ]]; then mkdir "$run/started"; fi\n'
              + "exec " + shlex.quote(sys.executable) + " -u " + command)
    plan = json.loads(git("show", rev + ":audit/spin-634-private-recovery/plan.json"))
    if "--seeds " + " ".join(map(str, plan["seeds"])) not in script:
        raise SystemExit("Old reference plan and template disagree")
    protected = ["index/verify.py", "index/verifier/MANIFEST.json", "verifier_commit", "entry.sha256"]
    (root / "launch.sha256").write_text("".join(f"{digest(root / p)}  {p}\n" for p in protected))
    (root / "run.sh").write_text(script)
    print(f"Staged only. No score started. See {root}/pins.log and the two preflight logs.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="new private directory on the long-lived scoring host")
    prepare(parser.parse_args().directory)
