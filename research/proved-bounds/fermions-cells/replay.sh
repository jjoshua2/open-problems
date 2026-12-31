#!/bin/bash
# replay.sh [programs at once]: proves all stored certificates again (1 to 4 minutes each, up to 5 GB for a large one), then the table floors.csv
cd "$(dirname "$0")"; mkdir -p floors.old; mv floors/*.json floors.old/
ls certificates/*.npz | xargs -n1 basename | sed 's/.npz//' | xargs -P ${1:-1} -n1 python3 floors.py | cut -c1-100
cp floors.old/mid_*.json floors/          # certificates of ../fermions-wide, proved there
python3 - <<'P'
import json, glob, os
for f in sorted(glob.glob("floors.old/*.json")):
    a, b = json.load(open(f)), json.load(open(f.replace(".old", "")))
    assert abs(a["value"] - b["value"]) < 1e-8 and all(abs(a["lost"][k] - b["lost"][k]) < 1e-6 for k in a["lost"]), f
P
[ $? = 0 ] && echo same floors as stored; rm -r floors.old
python3 cells.py | tail -1
