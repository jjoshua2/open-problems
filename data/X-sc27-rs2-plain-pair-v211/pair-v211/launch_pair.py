#!/usr/bin/env python3
"""Run the unchanged pinned verify.py pair, passing the scorer's existing --min-samples option.
The pair CLI has no sample-count flag and otherwise uses 65,536 per sampler.
Both samplers keep the pinned pair's planning, checks, checkpoints, resume and combination.
"""
import hashlib, json, os, pathlib, shlex, subprocess, sys
sys.dont_write_bytecode = True
BASE = pathlib.Path("/workspace/sc27-rs2-pair-v211")
INDEX = BASE / "index"
SAMPLES = 131072

def adapt(command):
    if (isinstance(command, list) and len(command) > 3
            and str(command[2]) == str(INDEX / "verifier" / "op_verify.py")
            and command[3] == "score"):
        if "--min-samples" in command or "--plain" not in command:
            raise RuntimeError("unexpected score command: " + shlex.join(map(str, command)))
        return list(command) + ["--min-samples", str(SAMPLES)]
    return command

def main():
    commit = subprocess.check_output(["git", "-C", str(INDEX), "rev-parse", "HEAD"], text=True).strip()
    if commit != "402ab7ac7caf6ce2fa761891bcf8934b6063b513":
        raise SystemExit("frozen index changed: " + commit)
    if subprocess.check_output(["git", "-C", str(INDEX), "status", "--porcelain", "--untracked-files=no"], text=True).strip():
        raise SystemExit("frozen index has local changes")
    plan = dict(index_commit=commit, verifier_commit=(INDEX/"verifier"/"REVISION").read_text().strip(),
                samples_per_sampler=SAMPLES, seeds=[27213301,27213303], max_hours_per_sampler=30,
                plain=True, chunk_size=16, checkpoint_interval_s=1800,
                wrapper_sha256=hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
    p = BASE / "budget.json"
    if p.exists():
        if json.loads(p.read_text()) != plan:
            raise SystemExit("budget.json differs; refusing to resume")
    else:
        p.write_text(json.dumps(plan, indent=2) + "\n")

    original = subprocess.call
    def call(command, *args, **kwargs):
        changed = adapt(command)
        if changed is not command:
            print("[budget] " + shlex.join(map(str, changed)), flush=True)
        return original(changed, *args, **kwargs)
    subprocess.call = call
    sys.path.insert(0, str(INDEX))
    import verify
    return verify.main(sys.argv[1:])

if __name__ == "__main__":
    sys.exit(main())
