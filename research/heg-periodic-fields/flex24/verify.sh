#!/bin/bash
# Rebuild compact reductions and check them against the saved JSON. No Monte Carlo.
source flex24/env.sh
root=$PWD
tmp=$(mktemp -d "$root/work/flex24/reduce-XXXXXXXX")
echo "Checking in $tmp"
mkdir -p "$tmp/flex24/data" "$tmp/work/flex24" "$tmp/reference"
for d in day grid motion guide31 follow release winding spinsector competition lowq spinfit spectra joint response exchange; do
    ln -s "$root/$d" "$tmp/$d"
done
cp flex24/{*.cpp,*.py} "$tmp/flex24/"
for card in flex24/data/*.json; do
    case "$card" in
        */angularPool.json|*/fullPool*.json|*/overlap.json|*/carried.json|*/wideScore.json|*/widePool*.json|*/wideGrid.json|*/rs32Pool*.json|*/verified.json|*/innerPool.json|*/innerGrid*.json)
            ln -s "$root/$card" "$tmp/reference/" ;;
        *) ln -s "$root/$card" "$tmp/flex24/data/" ;;
    esac
done
cd "$tmp"
run_heg motion/fresh.py --out work/flex24
run_heg motion/tail_summary.py --out work/flex24/tail_summary
for stem in freshA3A8 tail_summary; do
    cmp "work/flex24/$stem.json" "motion/data/$stem.json"
done
for mod in angular wide; do
    heg_cpu g++ -O3 -march=native -std=c++17 -fPIC -fopenmp -shared "flex24/$mod.cpp" -o "work/flex24/$mod.so"
done
run_heg flex24/score.py pool
for ids in '0 1' '2 3' '0 1 2 3'; do run_heg flex24/full.py pool $ids; done
run_heg flex24/overlap.py pool
run_heg flex24/carry.py pool
run_heg flex24/wide.py score
run_heg flex24/widerun.py pool 0 1 2
if [[ -f reference/widePool345.json ]]; then
    run_heg flex24/widerun.py pool 3 4 5
    run_heg flex24/widerun.py pool 0 1 2 3 4 5
fi
if [[ -f reference/wideGrid.json ]]; then run_heg flex24/widecarry.py pool; fi
for p in reference/rs32Pool*.json; do
    [[ -f "$p" ]] || continue
    ids=${p#reference/rs32Pool}
    ids=${ids%.json}
    [[ "$ids" =~ ^[0-5]+$ ]]
    args=()
    for ((i=0;i<${#ids};i++)); do args+=("${ids:i:1}"); done
    run_heg flex24/at32.py pool "${args[@]}"
done
if [[ -f reference/verified.json ]]; then run_heg flex24/finalcheck.py --save flex24/data/verified.json; fi
if [[ -f reference/innerPool.json ]]; then run_heg flex24/innerscore.py pool; fi
for n in 64 128; do
    if [[ -f reference/innerGrid$n.json ]]; then run_heg flex24/innergrid.py pool "$n"; fi
done
heg_cpu python3 - <<'PY'
from pathlib import Path
import json
saved=sorted(Path('reference').glob('*.json'))
assert len(saved)>=8
for path in saved:
    assert json.loads(path.read_bytes())==json.loads((Path('flex24/data')/path.name).read_bytes()),path
print('Reproduced all values from archived jobs',len(saved)+2,'summary files including primary tests')
PY
