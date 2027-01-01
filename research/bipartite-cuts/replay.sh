#!/bin/sh
set -eu
cd "$(dirname "$0")"
index=$(cd ../.. && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
ref=a007e337192819bb690869eadab9cbc5bb564d03
if test "$#" -eq 1; then
    cp "$1" "$tmp/base.csv"
else
    git -C "$index" show "$ref:BEST_CERTIFIED_LOWER_BOUNDS.csv" > "$tmp/base.csv"
fi
sha256sum -c SHA256SUMS >/dev/null
python3 -B independent.py "$index" > "$tmp/graphs"
cmp independent.csv "$tmp/graphs"
(
    cd upper
    sha256sum -c AUTHOR.sha256 >/dev/null
    python3 -B controls.py
    python3 -B verify.py "$index" > "$tmp/upper"
    cmp results.csv "$tmp/upper"
    python3 -B depth.py "$index" > "$tmp/depth"
    cmp depth.csv "$tmp/depth"
)
(
    cd lower
    python3 -B independent_lower.py patch.txt "$index" "$tmp/base.csv" > "$tmp/lower"
    cmp lower-replay.txt "$tmp/lower"
    python3 -B square_supplement.py "$index" "$tmp/base.csv" squares > "$tmp/square"
    cmp square-replay.csv "$tmp/square"
)
python3 -B certify.py > "$tmp/review"
cmp results.csv "$tmp/review"
echo 'PASS graph, trial, depth, lower, square and combined comparisons'
