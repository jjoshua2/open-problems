#!/bin/bash
# Scores every unscored state of a folder with the patched verifier, writing the scorecard next to it.
# usage: VERIFIER=<folder> score_all.sh DIR [SAMPLES for the sampling check, default 0]
for f in "$1"/*.h5; do r=$(basename "$f" .h5); [ -f "$f" ] && ! [ "$1/$r.json" -nt "$f" ] || continue
python "$VERIFIER/op_verify.py" mps-score --instance-file "$VERIFIER/instances/Hchain/$r.json" --mps "$f" --seed 1 --n-samples "${2:-0}" --out "$1/$r.json" 2>&1 | tail -1 | sed "s/^/$r /"; done
