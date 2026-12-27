#!/usr/bin/env bash
# Invoke one stage at a time from the research root. Keep the index at 83200af54.
set -euo pipefail
source starpair/env.sh
id=83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
root=${REPLAY_DIR:-work/starpair/repeat}
case ${1:-} in
  setup)
    "${CPU[@]}" "$R" "$INDEX/verify.py" --pins
    paths=$("${CPU[@]}" "$R" "$INDEX/verify.py" --upstream --path)
    test "${paths##*/}" = "$id"
    test ! -e "$UP"
    "${CPU[@]}" uv venv --python "$R" "$(dirname "$(dirname "$UP")")"
    "${CPU[@]}" uv pip install --python "$UP" -r "$paths/requirements.txt"
    ;;
  research)
    "${CPU[@]}" "$R" "$INDEX/verify.py" "${PAIR[@]}" --seeds 520230101 520230102 --dir "$root/researchpair"
    ;;
  first|second)
    mkdir -p "$root"
    d=$root/$1
    mkdir "$d"
    cmd=("${CPU[@]}" "$UP" -B "$INDEX/verify.py" --upstream)
    inputs=(--instance-file "$I" --state "$STATE" --params "$W" --chunk-size 16)
    "${cmd[@]}" logpsi-check "${inputs[@]}" --configs "$REF" | tee "$d/logpsi.log"
    variant=(--seed 520230201 --min-samples 8192)
    if [[ "$1" == second ]]; then
      variant=(--second --seed 520230202 --min-samples 49152)
    fi
    /usr/bin/time -v -o "$d/time.txt" "${cmd[@]}" score "${inputs[@]}" "${variant[@]}" \
      --max-hours 4 --progress "$d/progress.txt" --out "$d/card.json" 2>&1 | tee "$d/score.log"
    ;;
  *) echo 'usage: bash starpair/replay.sh setup|research|first|second' >&2; exit 2;;
esac
