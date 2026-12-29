#!/bin/bash
# HEG coordinator or worker entry point, once per assignment or handoff.
# No training, claim or submission is launched by this command.
set -euo pipefail
: "${INDEX:?Set INDEX to your dedicated research-index checkout}"
export CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
case "$(git -C "$INDEX" remote get-url origin)" in
    git@github.com:jjoshua2/open-problems|git@github.com:jjoshua2/open-problems.git|https://github.com/jjoshua2/open-problems|https://github.com/jjoshua2/open-problems.git) ;;
    *) echo 'Check the index origin' >&2; exit 2 ;;
esac
test "$(git -C "$INDEX" branch --show-current)" = research-index
# Only the coordinator's private index is refreshed. A running job must
# point at a previous immutable export, never this working tree.
exec 8>"$(git -C "$INDEX" rev-parse --absolute-git-dir)/heg-start.lock"
flock -n 8 || { echo 'Index launch already in progress' >&2; exit 1; }
d=$(mktemp -d "${TMPDIR:-/tmp}/heg-assignment.XXXXXXXX")
sh "$INDEX/start.sh" --json > "$d/brief.json"
rev=$(python3 -B - "$d/brief.json" <<'PY'
import json,sys
with open(sys.argv[1]) as f:
    print(json.load(f)['index_commit'])
PY
)
test "$rev" = "$(git -C "$INDEX" rev-parse HEAD)"
# With Git 2.34, archive on a partial clone can prefetch unrelated blobs.
git -C "$INDEX" ls-files -z -- AGENTS.md SWARM.md verify.py verifier |
    git -C "$INDEX" checkout-index --stdin -z --prefix="$d/"
test "$rev" = "$(git -C "$INDEX" rev-parse HEAD)"
python3 -B - "$d" <<'PY'
import json,pathlib,subprocess,sys
d=pathlib.Path(sys.argv[1])
j=json.loads((d/'brief.json').read_text())
pins=subprocess.check_output([sys.executable,'-B',str(d/'verify.py'),'--pins'],text=True)
if j['instructions']!=(d/'AGENTS.md').read_text() or dict(l.split() for l in pins.splitlines())!=j['pins']:
    raise SystemExit('Inconsistent policy or verifier snapshot')
print(j['instructions'])
print('index_commit',j['index_commit'])
print(pins,end='')
PY
printf 'Read the instructions above and pass the current SWARM.md prompt to each worker.\n'
printf 'Keep INDEX for claims and logs. For verifier processes only, use the frozen export.\n'
printf 'HEG_FROZEN_INDEX=%q\n' "$d"
