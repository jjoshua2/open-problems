#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")" && pwd)
index=$(cd "$src/../../.." && pwd)
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
cd "$scratch"
mkdir w
cp "$src/generate.cpp" .
g++ -std=c++17 -O3 generate.cpp -lgmpxx -lgmp -o generate
python3 -B "$src/jobs.py" > progress.txt
cmp runs.txt "$src/runs.txt"
python3 -B "$src/taper.py"
g++ -std=c++17 -O3 weighted.cpp -lgmpxx -lgmp -o weighted
./weighted 20O 10 > taper.log
cmp taper.log "$src/taper.log"
g++ -std=c++17 -O3 "$src/audit/full_rows.cpp" -lgmpxx -lgmp -o full_rows
python3 -B "$src/audit/check.py" "$index" "$scratch/w" "$scratch/full_rows" > replay.txt
cmp "$src/audit/audit.txt" replay.txt
python3 -B "$src/audit/strong.py" "$scratch/w" replay.txt > transfer.txt
cmp "$src/audit/strong.txt" transfer.txt
python3 -B "$src/summarize.py" "$src"
cmp bounds.csv "$src/bounds.csv"
cmp fields.csv "$src/fields.csv"
tail -3 replay.txt
tail -3 transfer.txt
