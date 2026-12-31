#!/bin/bash
# again.sh NAME STEPS : more polishing of a finished certificate; keeps the better one
set -e
cd "$(dirname "$0")"
python3 refine.py $1 48 $2
cp certificates/$1.npz certificates/$1_before.npz; cp floors/$1.json build/$1_before.json
mv certificates/$1_g48.npz certificates/$1.npz; python3 floors.py $1
/tmp/hub/rb/fermions-cells/breaker/check.sh $1
