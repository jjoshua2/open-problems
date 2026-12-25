#!/bin/bash
# Repeats the whole audit. Usage: run_all.sh WORKDIR   (needs git, python3 with venv, network; Lean is separate)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); w=$(mkdir -p "$1" && cd "$1" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
PKG=062eb319e6a77574bde680c197199c8fd28125a3; ATOM=21f1ca185f631f03ba897679a5faa4ff527fecf6
REG=a478042a4c668d4b675653ca858d3bf4358587be; QMBL=8f93cdc52874c5da118c520485f6ce9b5d2eda16
for c in $PKG $ATOM $REG; do git -C "$repo" cat-file -e "$c^{commit}" 2>/dev/null || git -C "$repo" fetch -q origin "$c"; done
mkdir -p "$w/package" "$w/atoms" "$w/qmbl"
git -C "$repo" show $PKG:research/certified-molecule-united-atom/united_atom_proofs.tar.gz | tar xz -C "$w/package"
git -C "$repo" show $ATOM:research/certified-atom-continuum/atomic_bundle.tar.gz | tar xz -C "$w/atoms"
git -C "$repo" show $REG:CERTIFIED_LOWER_BOUNDS.md > "$w/registry.md"
git -C "$repo" show $REG:BEST_CERTIFIED_LOWER_BOUNDS.csv > "$w/best.csv"
if [ ! -d "$w/qmbl/data" ]; then
  git -C "$w/qmbl" init -q
  git -C "$w/qmbl" fetch -q --depth 1 https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard $QMBL
  git -C "$w/qmbl" checkout -q FETCH_HEAD
fi
python3 -m venv "$w/venv"; "$w/venv/bin/pip" -q install -r "$here/audit/requirements.txt"
py="$w/venv/bin/python"; export OMP_NUM_THREADS=1; cd "$here/audit"; mkdir -p ../logs
(cd "$w/package" && "$py" independent_united.py) > ../logs/package_checker.log
"$py" audit_inputs.py "$w/qmbl" "$w/package" "$w/registry.md" "$w/best.csv" > ../logs/audit_inputs.log
"$py" audit_atoms.py "$w/package" "$w/atoms" > ../logs/audit_atoms.log
"$py" direct_triplets.py "$w/package" "$w/atoms" > ../logs/direct_triplets.log
"$py" make_lean_data.py "$w/qmbl" "$w/package" "$w/registry.md" ../lean/UnitedAtom/Data.lean --check > ../logs/lean_data.log
"$py" attack.py "$w/package" "$w/atoms" > ../logs/attack.log &
"$py" hf_compare.py "$w/qmbl" "$w/package" > ../logs/hf_compare.log
wait $!
tail -n 3 ../logs/*.log
