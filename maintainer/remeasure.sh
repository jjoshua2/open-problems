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
# the jail (only for code the maintainers trust). XLA_PYTHON_CLIENT_PREALLOCATE and XLA_PYTHON_CLIENT_MEM_FRACTION
# reach the jail when set: a `python` state runs JAX in a second process next to the verifier's, and with JAX's
# default preallocation of 75 % of the card the two do not fit (2026-12-21).
# SECOND_TO=<score json of an earlier measurement> runs one measurement with the verifier's second sampler and
# local-energy code (op_verify.py score --second, v1.12) and combines it with that one: the second measurement
# that an energy below a projected or extrapolated reference needs before any public claim.
# Watchdog (2026-12-23): with a verifier that has `score --progress` (v1.14.3), each measurement writes how far it has
# come; it is stopped when no sample is recorded after WATCHDOG_FIRST seconds (default 2 h), or when the samples so far
# project more than WATCHDOG_MAX seconds (default 48 h) for the whole budget. The entry then could not be measured:
# $work/could_not_measure.txt says why, no entry.json is written and the script exits 4. Not a failed check.
# Exact MPS contractions (mps-score) record no samples and are not watched.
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
    if "\t" in raw[:len(raw)-len(raw.lstrip())]: sys.exit("metadata.yaml: indent with spaces, not tabs")
    line = strip(raw).rstrip()
    if not line.strip(): continue
    indent = len(line) - len(line.lstrip(" "))
    if indent % 2: sys.exit("metadata.yaml: indent by two spaces")
    m = re.match(r"([A-Za-z_][A-Za-z0-9_]*):(?:\s+(.*))?$", line[indent:])
    if not m: sys.exit(f"metadata.yaml: expected key: value in {raw!r}")
    if m.group(1) in ("__proto__", "constructor", "prototype"): sys.exit("metadata.yaml: forbidden metadata key")
    while stack[-1][0] >= indent: stack.pop()
    if m.group(1) in stack[-1][1]: sys.exit("metadata.yaml: duplicate metadata key")
    if (m.group(2) or "").strip() == "":
        stack[-1][1][m.group(1)] = {}; stack.append((indent, stack[-1][1][m.group(1)]))
    else: stack[-1][1][m.group(1)] = scalar(m.group(2))
v = root
for k in sys.argv[2].split("."): v = v.get(k) if isinstance(v, dict) else None
if sys.argv[2] == "state.framework" and (not isinstance(v, str) or v not in ("flax", "torch", "jax", "julia", "c", "python", "mps", "deterministic")):
    sys.exit("missing or unsupported state.framework; no code was run")
print("" if v is None or v == {} else v)
PY
}

framework=$(field state.framework)
case "$framework" in
  flax|torch|jax|julia|c|python|mps) ;;
  deterministic) echo "deterministic evaluation is not enabled; no code was run" >&2; exit 2 ;;
  *) echo "missing or unsupported state.framework; no code was run" >&2; exit 2 ;;
esac
entry_point=$(field state.entry_point); build=$(field state.build)
kernel=$(field state.kernel); code_url=$(field state.code_url); adapter=$(field state.adapter)
ckpt_url=$(field state.checkpoint_url); sha=$(field state.checkpoint_sha256)
mkdir -p "$work"
work=$(cd "$work" && pwd)
# code_url is https://github.com/<owner>/<repo>/tree/<commit>[/<folder>] (the folder, 2026-12-21: entry_point
# and build are relative to it, and the measurements start there)
if [[ $code_url =~ ^https://github\.com/([^/]+)/([^/]+)/tree/([0-9a-f]{7,40})(/(.+))?$ ]]; then
  repo="https://github.com/${BASH_REMATCH[1]}/${BASH_REMATCH[2]}.git"; commit=${BASH_REMATCH[3]}
  sub=${BASH_REMATCH[5]%/}
  [[ /$sub/ == */../* ]] && { echo "code_url folder must not contain ..: $code_url" >&2; exit 2; }
  # blobless (2026-12-28): only the files of the commit are fetched, at the checkout; a full clone of a large
  # repository (9 GB) filled a host's disk
  [[ -d $work/code/.git ]] || git clone --quiet --filter=blob:none --no-checkout "$repo" "$work/code"
  git -C "$work/code" checkout --quiet "$commit"
  codedir=$work/code${sub:+/$sub}
  [[ -d $codedir ]] || { echo "no folder $sub at $commit" >&2; exit 2; }
  [[ -n $adapter ]] && cp "$entry/$adapter" "$codedir/$adapter"
else
  echo "code_url must be https://github.com/<owner>/<repo>/tree/<commit>[/<folder>]: $code_url" >&2; exit 2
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
# Unbuffered python (2026-12-26): a measurement the watchdog stops keeps everything it printed in the log.
runit() { "${jail[@]}" bash -c 'cd "$1" && shift && export PYTHONUNBUFFERED=1 && "$@"' _ "$codedir" "$@"; }
[[ -n $build ]] && runit bash -c "$build"
for s in "${seeds[@]}"; do
  if [[ $framework == mps ]]; then
    runit "$py" -u "$verifier/op_verify.py" mps-score --instance-file "$inst" --mps "$ckpt" --seed "$s" --out "$work/score_$s.json" || true
  else
    spec=$entry_point; [[ $framework != flax ]] && spec="$framework:$entry_point"
    args=(--instance-file "$inst" --state "$spec" "${params[@]}" --max-hours "$hours")
    [[ -n $kernel ]] && args+=(--kernel "$kernel")
    [[ -n ${CHUNK_SIZE:-} ]] && args+=(--chunk-size "$CHUNK_SIZE")
    [[ -n ${SECOND_TO:-} ]] && args+=(--second)
    if grep -q -- '"--progress"' "$verifier/op_verify.py"; then
      pf=$work/progress_$s.txt; rm -f "$pf"
      # its own process group, so that a stop reaches the jail and everything in it
      setsid "${jail[@]}" bash -c 'cd "$1" && shift && export PYTHONUNBUFFERED=1 && "$@"' _ "$codedir" \
        "$py" -u "$verifier/op_verify.py" score "${args[@]}" --seed "$s" --out "$work/score_$s.json" --progress "$pf" &
      pid=$!; t0=$(date +%s); why=
      while kill -0 "$pid" 2>/dev/null; do
        sleep "${WATCHDOG_POLL:-60}"; kill -0 "$pid" 2>/dev/null || break
        el=$(( $(date +%s) - t0 ))
        if [[ ! -s $pf ]]; then
          (( el > ${WATCHDOG_FIRST:-7200} )) && why="no sample after $(( el / 60 )) min"
        else
          done=; budget=; secs=; read -r done budget secs < "$pf" || true
          # a line that is not three numbers is skipped (the verifier renames a full file into place, but be safe)
          if [[ $done =~ ^[0-9]+$ && $budget =~ ^[0-9]+$ && $secs =~ ^[0-9]+(\.[0-9]*)?$ ]] && (( done > 0 )); then
            # time to the first block, then the budget at the rate so far
            est=$(( el - ${secs%.*} + budget * ${secs%.*} / done ))
            (( est > ${WATCHDOG_MAX:-172800} )) && why="$done of $budget samples after $(( el / 60 )) min: about $(( est / 3600 )) h for the budget"
          fi
        fi
        [[ -n $why ]] && { kill -TERM -- "-$pid" 2>/dev/null || true; sleep 10; kill -KILL -- "-$pid" 2>/dev/null || true; break; }
      done
      wait "$pid" 2>/dev/null || true
      if [[ -n $why ]]; then
        echo "seed $s: could not be measured: $why (watchdog, maintainer/remeasure.sh)" | tee -a "$work/could_not_measure.txt" >&2
        rm -f "$work/score_$s.json"    # a stopped measurement leaves no score
        exit 4
      fi
    else
      runit "$py" -u "$verifier/op_verify.py" score "${args[@]}" --seed "$s" --out "$work/score_$s.json" || true
    fi
  fi
done
if [[ -n ${SECOND_TO:-} ]]; then pair=("$SECOND_TO" "$work/score_${seeds[0]}.json"); else pair=("$work/score_${seeds[0]}.json" "$work/score_${seeds[1]}.json"); fi
PYTHONUNBUFFERED=1 "$py" -u "$verifier/op_verify.py" combine --instance-file "$inst" "${pair[@]}" --out "$work/entry.json"
