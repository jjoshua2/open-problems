"""Recheck an archived QMBL checkpoint from the research-index audit."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import urllib.parse
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "audit" / "checkpoints.csv"
CLOSED = TABLE.parent / "followup" / "closed_inputs.csv"
Q04 = TABLE.parent / "followup" / "q04_inputs.csv"
PREVIOUS = TABLE.parent / "followup" / "previous_inputs.csv"
ARTIFACTS = "jjoshua2/qmbl-artifacts/68555adfa58204176e6b44fda5df8758708e7ae8/"
PAIR_REVISION = "93bfcc4760c29f6d48468a032815febfd22f6ccd"
PAIR_FILES = {
    39: ("39-v22-pair.json", "357f9e33c45f0200cb065ce5083cde87da72a6db7939d8cc51cde3a26b61938c"),
    64: ("64-pair.json", "0bfa65fb3afb50de81735c307a3734e6a898351f8296dbdb29a7bd337ddf5260"),
    85: ("85-v22-pair.json", "e65817987f6df8b84c5f3ebc03b5a324f5f192fe6dd0ef8f8c23bcd6649c20f5"),
}


def checkpoint(pr, q04=False):
    matches = []
    for path in (TABLE, CLOSED, Q04):
        with path.open(newline="") as f:
            matches.extend(r for r in csv.DictReader(f) if r["pr"] == str(pr))
    if len(matches) != 1:
        raise ValueError("Expected one archived checkpoint for this PR. See VERIFIER_AUDIT.md.")
    current = matches[0]
    if not q04:
        return current
    with (Q04.parent / "accelerated.csv").open(newline="") as f:
        cards = [r for r in csv.DictReader(f) if r["pr"] == str(pr)]
    with PREVIOUS.open(newline="") as f:
        prior = [r for r in csv.DictReader(f) if r["pr"] == str(pr)]
    if len(cards) != 1 or len(prior) > 1:
        raise ValueError("Expected one archived Q-04 pair for this PR")
    row = (prior or matches)[0]
    if row["instance"] != current["instance"] or row["instance"] != cards[0]["instance"]:
        raise ValueError("Archived Q-04 instance mismatch")
    return row


def resubmissions():
    """Map later reports of the same accelerated measurement to their original pins."""
    with (Q04.parent / "resubmissions.csv").open(newline="") as f:
        aliases = [r for r in csv.DictReader(f) if r["evidence"] == "accelerated"]
    with (Q04.parent / "accelerated.csv").open(newline="") as f:
        pairs = {r["pr"]: r for r in csv.DictReader(f)}
    mapping = {}
    for a in aliases:
        pr, prior = a["pr"], a["prior_pr"]
        pin = checkpoint(prior, q04=True)
        if (pr in mapping or pr in pairs or not pr.isdecimal() or
                any(a[k] != pin[k] for k in ("instance", "code_commit", "weights_sha256")) or
                any(a[k] != pairs[prior][k] for k in ("folder", "energy", "sigma", "seed_1", "seed_2"))):
            raise ValueError(f"Inconsistent Q-04 resubmission #{pr}")
        mapping[pr] = prior
    return mapping


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check(p, sha):
    if len(sha) != 64 or digest(p) != sha:
        raise ValueError(f"SHA-256 mismatch or missing pin for {p}")
    return p.resolve()


def materialize(cache, name, source, sha):
    if Path(name).name != name or name in ("", ".", ".."):
        raise ValueError("Cache inputs must have plain file names")
    p = cache / name
    if not p.exists():
        prefix = "https://raw.githubusercontent.com/"
        if not source.startswith((prefix + "jjoshua2/open-problems/", prefix + ARTIFACTS,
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


def host_sources(row, cache, prefix, checkout):
    """Archive the exact C++ files beside state.py, as supported by all six loaders."""
    pins = json.loads((TABLE.parent / "host_sources.json").read_text()).get(row["pr"])
    if not pins or pins["commit"] != row["code_commit"] or not pins["sources"]:
        raise ValueError("Missing or stale host source pins")
    seen = set()
    for path, sha in pins["sources"].items():
        name = Path(path).name
        if (not path.startswith("research/") or ".." in Path(path).parts or
                not name.endswith(".cpp") or name in seen):
            raise ValueError(f"Unexpected host source {path}")
        seen.add(name)
        if checkout is None:
            materialize(cache, name, prefix + path, sha)
        else:
            check(checkout / path, sha)


def inputs(row, cache, checkout=None):
    prefix = "https://raw.githubusercontent.com/jjoshua2/open-problems/" + row["code_commit"] + "/"
    host = row["framework"] == "python"
    if checkout is not None:
        if not host:
            raise ValueError("--checkout is only supported for a compiled host state")
        def git(*args):
            return subprocess.check_output(["git", "-C", str(checkout), *args], text=True).strip()
        if git("rev-parse", "HEAD") != row["code_commit"] or git("status", "--porcelain"):
            raise ValueError("Host state requires a clean pinned source checkout")
        state = check(checkout / row["code_path"], row["state_sha256"])
    else:
        state = materialize(cache, "state.py", row["code_url"], row["state_sha256"])
        base = row["code_url"].rsplit("/", 1)[0]
        for name, sha in json.loads(row.get("adjacent_files", "{}")).items():
            if not name.endswith(".py") or not name[:-3].isidentifier() or name == "state.py":
                raise ValueError(f"Unexpected adjacent source file {name}")
            materialize(cache, name, base + "/" + name, sha)
    if host:
        host_sources(row, cache, prefix, checkout)
    url = row["weights_url"]
    if checkout is not None and url.startswith(prefix):
        params = check(checkout / url[len(prefix):], row["weights_sha256"])
    else:
        suffix = Path(urllib.parse.urlparse(url).path).suffix
        params = materialize(cache, "params" + suffix, url, row["weights_sha256"])
    inst = materialize(cache, "instance.json", row["instance_url"], row["instance_sha256"])
    if json.loads(inst.read_text())["instance_id"] != row["instance"]:
        raise ValueError("Wrong instance")
    return ["--instance-file", str(inst), "--state", f"{row['framework']}:{state}:{row['entry']}",
            "--params", str(params)]


def replay_plan(row):
    """Read the archived settings without trusting historical paths or executing saved commands."""
    pr = int(row["pr"])
    if pr not in PAIR_FILES:
        raise ValueError("No recorded 2.2 research pair for this checkpoint")
    name, sha = PAIR_FILES[pr]
    plan = json.loads(check(Q04.parent / name, sha).read_text())["plan.json"]
    src = plan["provenance"]
    if (src["verifier_commit"] != PAIR_REVISION or plan["instance_id"] != row["instance"]
            or src["framework"] != row["framework"] or src["entry_point"] != row["entry"]
            or src["checkpoint_sha256"] != row["weights_sha256"]
            or src["state_file_sha256"] != row["state_sha256"]):
        raise ValueError("Archived pair and requested checkpoint differ")
    return plan


def replay_settings(row):
    plan = replay_plan(row)
    ix = plan["inputs"].index("--chunk-size")
    return plan["seeds"], int(plan["inputs"][ix + 1]), float(plan["max_hours"])


def replay_runner():
    """Keep the runner and scorer together at the historical revision."""
    sys.path.insert(0, str(ROOT))
    import verify
    if verify.bundle_revision() == PAIR_REVISION:
        folder = verify.BUNDLE
    else:
        folder = verify.checkout("jjoshua2/verifier", PAIR_REVISION)
    print(f"Replaying the archived research pair at {PAIR_REVISION}. "
          "These seeds do not add independent evidence.", file=sys.stderr)
    return [sys.executable, str(folder / "run_pair.py")]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("pr", type=int)
    ap.add_argument("--q04", action="store_true",
                    help="Use the checkpoint matching the accelerated Q-04 scorecards, even if superseded")
    ap.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "qmbl-rechecks")
    ap.add_argument("--checkout", type=Path, help="optional pinned worktree for compiled Python host states")
    ap.add_argument("--dir", type=Path, help="new pair directory")
    ap.add_argument("--prepare", action="store_true", help="check inputs and print the cache directory, then stop")
    ap.add_argument("--seeds", type=int, nargs=2)
    ap.add_argument("--replay-pair", action="store_true",
                    help="Replay the archived 2.2 pair with its original scorer and settings (#39, #64, #85)")
    ap.add_argument("--chunk-size", type=int, help="Local-energy batch size. Keep the original seeds if retrying after an allocation failure.")
    ap.add_argument("--spin-batch", type=int, help="Limit spin proposals per model call, keeping all chains and replicas")
    ap.add_argument("--max-hours", type=float)
    a = ap.parse_args(argv)
    if a.chunk_size is not None and a.chunk_size < 1:
        ap.error("Chunk size must be positive")
    try:
        original = resubmissions().get(str(a.pr))
        if original:
            print(f"Report #{a.pr} quotes the archived measurement on #{original}.", file=sys.stderr)
            a.pr, a.q04 = int(original), True
        row = checkpoint(a.pr, q04=a.q04)
    except ValueError as e:
        ap.error(str(e))
    if not a.prepare and not a.dir:
        ap.error("Supply a new --dir or use --prepare")
    if a.spin_batch is not None and (a.spin_batch < 1 or a.replay_pair or row["framework"] not in ("jax", "flax")
                                    or row["instance"].split("/")[0] not in
                                    ("Heisenberg", "J1J2", "TFIsing", "ShastrySutherland")):
        ap.error("--spin-batch requires a positive size and a fresh JAX or Flax spin pair")
    runner = [sys.executable, str(ROOT / "verify.py"), "pair"]
    if a.replay_pair:
        try:
            settings = replay_settings(row)
        except (OSError, ValueError) as e:
            ap.error(str(e))
        supplied = (a.seeds, a.chunk_size, a.max_hours)
        if any(v is not None and v != expected for v, expected in zip(supplied, settings)):
            ap.error("A replay must keep both seeds, chunk size and time limit. Omit overrides.")
        a.seeds, a.chunk_size, a.max_hours = settings
        runner = replay_runner()
    elif a.max_hours is None:
        a.max_hours = 4
    cache = a.cache / str(a.pr) / row["weights_sha256"]
    print(f"Archived PR #{a.pr}, {row['instance']}, checkpoint {row['weights_sha256']}", file=sys.stderr)
    try:
        args = inputs(row, cache, a.checkout)
        if a.replay_pair:
            inst = json.loads((cache / "instance.json").read_text())
            data = json.dumps(inst, sort_keys=True, separators=(",", ":"), allow_nan=False)
            if hashlib.sha256(data.encode()).hexdigest() != replay_plan(row)["provenance"]["instance_sha256"]:
                raise ValueError("Instance or reference rows differ from the archived pair")
    except (ValueError, OSError, subprocess.CalledProcessError) as e:
        ap.error(str(e))
    if a.prepare:
        print(cache.resolve())
        return 0
    cmd = [*runner, *args, "--dir", str(a.dir), "--max-hours", str(a.max_hours)]
    if a.chunk_size or row["framework"] == "python" or a.pr == 85:
        cmd.extend(["--chunk-size", str(a.chunk_size or (4096 if a.pr == 85 else 8192))])
    if a.spin_batch is not None:
        cmd.extend(["--spin-batch", str(a.spin_batch)])
    if row["framework"] == "python":
        cmd.extend(["--host-chunk", "65536"])
    if a.seeds is not None:
        cmd.extend(["--seeds", *map(str, a.seeds)])
    if row["framework"] == "python":
        # A clean build for every pair also prevents reusing a stale object
        # when compiler flags or the Python environment have changed.
        with tempfile.TemporaryDirectory(prefix="qmbl-host-") as build:
            return subprocess.call(cmd, env=dict(os.environ, QMBL_BUILD_DIR=build))
    return subprocess.call(cmd)


if __name__ == "__main__":
    sys.exit(main())
