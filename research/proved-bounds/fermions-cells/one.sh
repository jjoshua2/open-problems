#!/bin/bash
set -e
cd "$(dirname "$0")"
python3 cell.py $1 "$2" $3
python3 cellproof.py $1
python3 floors.py $1
