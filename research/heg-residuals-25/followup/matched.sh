#!/usr/bin/env bash
# Run in heg-residuals-25 with PYTHONPATH set as in README.
set -euo pipefail
seed=${1:?seed}
case "$seed" in
    510290|510291) options=() ;;
    510292|510293) options=(--one) ;;
    *) exit 2 ;;
esac
work=$(mktemp -d)
root=$PWD
mkdir "$work/51"
for f in instance.json params.npz state.py ; do
    ln -s "$root/51/$f" "$work/51/$f"
done
(
    cd "$work"
    python -u "$root/sample.py" 51 "$seed" 96 2048 14 "${options[@]}"
)
python -u followup/matched.py "$seed" "$work/51/$seed.npz"
# Keep the small per-seed summaries and logs. Clean only our temporary directory.
rm -f "$work/51/$seed.npz"
