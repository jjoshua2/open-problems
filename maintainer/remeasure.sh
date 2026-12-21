#!/usr/bin/env bash
# Re-measure one entry on a GPU host: fetch its code and checkpoint, check the checksum, measure
# the state twice with independent seeds and combine the two into entry.json.
#
#   maintainer/remeasure.sh <entry folder> <QMBL instance file> <work dir> [max hours per measurement]
#   e.g. VERIFIER=~/verifier maintainer/remeasure.sh submissions/J1J2/square_100_P_0.5/2026-10-08_lab_vit \
#            ~/qmbl/data/J1J2/square_100_P_0.5.json work/2026-10-08_lab_vit 4
#
# VERIFIER is a checkout of quantum-many-body-leaderboard/verifier (default: ../verifier next to
# this repository). Run it in the verifier's environment (its requirements.txt, plus
# requirements-torch/-julia/-mps.txt for those states) on a card picked by the host's own policy;
# the script never chooses a GPU. The QMBL instance file comes from a current QMBL checkout, so
# the energy to beat is the live one. Seeds are drawn here, not taken from the entry.
# The host needs bash, git, curl, sha256sum, unshare (util-linux, with unprivileged user namespaces)
# and the verifier's python, not node.
#
# The entry's code (its build command and both measurements) runs in maintainer/jail.sh: it sees only
# the work directory (writable), the verifier and the verifier environment (read-only), with no network,
# none of this user's other files and no other process. Downloads happen before, outside the jail.
# state.adapter (2026-12-16), where set, is a file in the entry folder copied into the code checkout
# after the checkout, so that the entry point can live in it.
# VERIFIER_PY is the verifier environment's python (default: python on PATH). CHUNK_SIZE is passed as
# --chunk-size: NetKet evaluates the local energies in chunks of that many samples, which bounds GPU memory
# and leaves the energy unchanged (the 8 x 8 GCNN of 2026-12 needs about 1024 on a 40 GB card). SANDBOX=0 runs without
# the jail (only for code the maintainers trust).
# SECOND_TO=<score json of an earlier measurement> runs one measurement with the verifier's second sampler and
# local-energy code (op_verify.py score --second, v1.12) and combines it with that one: the second measurement
# that an energy below a projected or extrapolated reference needs before any public claim.
set -euo pipefail
entry=$1; inst=$2; work=$3; hours=${4:-4}
here=$(cd "$(dirname "$0")/.." && pwd)
verifier=${VERIFIER:-$here/../verifier}
[[ -f $verifier/op_verify.py ]] || { echo "no verifier at $verifier (set VERIFIER)" >&2; exit 2; }
verifier=$(cd "$verifier" && pwd)
meta="$entry/metadata.yaml"
[[ -f $meta ]] || { echo "no $meta" >&2; exit 2; }
# One field of metadata.yaml, read in python so the GPU host needs no node. CI has already checked
# the file with scripts/validate.mjs, so this reads the same plain subset: key: value, blocks
# indented by two spaces, # comments, quoted or plain scalars. A null or missing field prints "".
field() { python - "$meta" "$1" <<'PY'
import json, re, sys
def strip(line):
    q = None; i = 0
    while i < len(line):
        c = line[i]
        if q:
            if c == "\\" and q == '"': i += 1
            elif c == q: q = None
        elif c in "\"'": q = c
        elif c == "#" and (i == 0 or line[i - 1].isspace()): return line[:i]
        i += 1
    return line
def scalar(s):
    s = s.strip()
    if s in ("", "~", "null"): return None
    if s.startswith('"'): return json.loads(s)
    if s.startswith("'"): return s[1:-1].replace("''", "'")
    return s
root = {}; stack = [(-1, root)]
for raw in open(sys.argv[1], encoding="utf-8").read().splitlines():
    line = strip(raw).rstrip()
    if not line.strip(): continue
    indent = len(line) - len(line.lstrip(" "))
    m = re.match(r"([A-Za-z_][A-Za-z0-9_]*):(?:\s+(.*))?$", line[indent:])
    if not m: sys.exit(f"metadata.yaml: expected key: value in {raw!r}")
    while stack[-1][0] >= indent: stack.pop()
    if (m.group(2) or "").strip() == "":
        stack[-1][1][m.group(1)] = {}; stack.append((indent, stack[-1][1][m.group(1)]))
    else: stack[-1][1][m.group(1)] = scalar(m.group(2))
v = root
for k in sys.argv[2].split("."): v = v.get(k) if isinstance(v, dict) else None
print("" if v is None or v == {} else v)
PY
}

framework=$(field state.framework); entry_point=$(field state.entry_point); build=$(field state.build)
kernel=$(field state.kernel); code_url=$(field state.code_url); adapter=$(field state.adapter)
ckpt_url=$(field state.checkpoint_url); sha=$(field state.checkpoint_sha256)
mkdir -p "$work"
work=$(cd "$work" && pwd)
# code_url is https://github.com/<owner>/<repo>/tree/<commit>
if [[ $code_url =~ ^https://github\.com/([^/]+)/([^/]+)/tree/([0-9a-f]{7,40})$ ]]; then
  repo="https://github.com/${BASH_REMATCH[1]}/${BASH_REMATCH[2]}.git"; commit=${BASH_REMATCH[3]}
  [[ -d $work/code/.git ]] || git clone --quiet "$repo" "$work/code"
  git -C "$work/code" checkout --quiet "$commit"
  [[ -n $adapter ]] && cp "$entry/$adapter" "$work/code/$adapter"
else
  echo "code_url must be https://github.com/<owner>/<repo>/tree/<commit>: $code_url" >&2; exit 2
fi
# The checkpoint keeps its file name: some loaders read the format from the extension (.npz, .msgpack).
params=()
if [[ -n $ckpt_url ]]; then
  ckpt="$work/$(basename "${ckpt_url%%\?*}")"
  [[ -f $ckpt ]] || curl -fsSL -o "$ckpt" "$ckpt_url"
  echo "$sha  $ckpt" | sha256sum -c --quiet || { echo "checkpoint checksum differs from metadata.yaml" >&2; exit 2; }
  params=(--params "$ckpt")
fi

seeds=($(od -An -N8 -tu4 /dev/urandom))
[[ -n ${SECOND_TO:-} ]] && seeds=("${seeds[0]}")
py=$(command -v "${VERIFIER_PY:-python}")
cp "$inst" "$work/instance.json"; inst=$work/instance.json      # inside the work directory, so the jail sees it
if [[ ${SANDBOX:-1} == 1 ]]; then
  venv=$("$py" -c 'import sys; print(sys.prefix)'); base=$("$py" -c 'import sys; print(sys.base_prefix)')
  jail=("$here/maintainer/jail.sh" "$work" --ro "$verifier" --ro "$venv" --ro "$base" --)
else
  jail=()
fi
runit() { "${jail[@]}" bash -c 'cd "$1" && shift && "$@"' _ "$work/code" "$@"; }
[[ -n $build ]] && runit bash -c "$build"
for s in "${seeds[@]}"; do
  if [[ $framework == mps ]]; then
    runit "$py" "$verifier/op_verify.py" mps-score --instance-file "$inst" --mps "$ckpt" --seed "$s" --out "$work/score_$s.json" || true
  else
    spec=$entry_point; [[ $framework != flax ]] && spec="$framework:$entry_point"
    args=(--instance-file "$inst" --state "$spec" "${params[@]}" --max-hours "$hours")
    [[ -n $kernel ]] && args+=(--kernel "$kernel")
    [[ -n ${CHUNK_SIZE:-} ]] && args+=(--chunk-size "$CHUNK_SIZE")
    [[ -n ${SECOND_TO:-} ]] && args+=(--second)
    runit "$py" "$verifier/op_verify.py" score "${args[@]}" --seed "$s" --out "$work/score_$s.json" || true
  fi
done
if [[ -n ${SECOND_TO:-} ]]; then pair=("$SECOND_TO" "$work/score_${seeds[0]}.json"); else pair=("$work/score_${seeds[0]}.json" "$work/score_${seeds[1]}.json"); fi
"$py" "$verifier/op_verify.py" combine --instance-file "$inst" "${pair[@]}" --out "$work/entry.json"
