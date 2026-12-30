set -eu
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
# Run in a copy of the research folder. The source stage overwrites raw evidence.
bash batch.sh
python transfer.py
for job in chain ring1 ring2 ring3 ring4 ring6; do
    bash batch.sh "${job}big" "$job" --budget 256 --seed 872
    python narrow.py "$job" > "raw/${job}small.json" 2> "raw/${job}small.log"
done
scratch=$(mktemp -d)
bash batch.sh ring6repeat ring6 --save "$scratch/repeat"
python export.py "$scratch/repeat" 100 "$scratch/m100.npz"
w=$(python -c 'import json, transfer; print(transfer.predict(json.load(open("raw/ring6.json")),.6)["weight"])')
python spin_check.py "$scratch/m100.npz" .6 "$w" > raw/check112.json
for d in 16 24 32; do
    python compact.py "$scratch/m100.npz" "$d" "ring6-D$d.npz"
    python spin_check.py "ring6-D$d.npz" .6 "$w" > "raw/compact$d.json"
done
python score.py

for k in 4 6; do
    for dim in 112 256; do
        p=ring${k}n${dim}
        python narrow_replay.py ring$k "$dim" "$scratch/$p" > "raw/$p.json" 2> "raw/$p.log"
        python export.py "$scratch/$p" 100 "$scratch/$p.npz"
        python confirm.py "$p" "$scratch/$p.npz"
    done
done
for dim in 48 64 80; do python confirm.py ring4n112 "$scratch/ring4n112.npz" "$dim"; done
python confirm.py ring6n112 "$scratch/ring6n112.npz" 32
python audit.py
