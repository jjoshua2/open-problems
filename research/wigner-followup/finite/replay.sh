#!/bin/sh
# Use assertions, strict IEEE arithmetic and the supplied x86-64 MPFR ABI.
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off signed.cpp -Wl,-l:libmpfr.so.6 -o "$tmp/verify"
for name in *.json
do
    stem=${name%.json}
    python3 -B make_input2d.py "$name" > "$tmp/$stem.in"
    cmp "$tmp/$stem.in" "$stem.in"
    "$tmp/verify" 14 < "$tmp/$stem.in" > "$tmp/$stem.out"
    cmp "$tmp/$stem.out" "$stem.out"
    echo "$stem PASS"
done
# map.py uses paths relative to the package and rewrites comparison.csv.
cp comparison.csv "$tmp/expected"
python3 -B map.py > "$tmp/summary"
cmp "$tmp/expected" comparison.csv
cmp "$tmp/summary" map.log
cat "$tmp/summary"
