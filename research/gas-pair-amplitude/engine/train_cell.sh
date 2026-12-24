#!/bin/bash
# Trains one 14-electron cell, starting from the state of another density: every number is scaled by (rs/start_rs)^0.7.
# usage: train_cell.sh rs start.txt start_rs name     (about 7 minutes on 4 cores; writes name.txt, name.log, name.e)
set -e
rs=$1; name=$4; here=$(dirname "$0")
cell="7 7 $rs 24 24 6 6 3 4 4" # electrons, rs, ranges |G|^2 of U, Y, S, T and the three-electron terms, lifts up to D = 4 with K^2 <= 4
awk -v f="$(python3 -c "print(($rs/$3)**0.7)")" '/^#/ {print; next} {$NF = sprintf("%.12g", $NF * f); print}' "$2" > "$name.start"
{
  "$here/train" $cell "$name.start" "$name.txt" 2 20000 U,Y 1 11 100 4
  "$here/train" $cell "$name.txt" "$name.txt" 2 30000 U,Y,S,T,L 1 12 100 4
  "$here/train" $cell "$name.txt" "$name.txt" 4 40000 U,Y,S,T,3v,3a,L 1 13 100 4
  "$here/train" $cell "$name.txt" "$name.txt" 2 80000 U,Y,S,T,3v,3a,L 0.7 14 100 4
} > "$name.log" 2>&1
"$here/energy" $cell "$name.txt" 400000 21 > "$name.e"
