#!/bin/bash
# Trains one cell from a start file and measures its energy.
# usage: train_cell.sh "sc 7 7 0.9" "24 24 6 6 3 4" start.txt name samples energy_samples
#   cell: lattice (sc, bcc, fcc), electrons of each spin, rs
#   ranges: largest |G|^2 of U, Y, S, T and the three-electron terms, highest lift, in units of (2 pi)^2 / volume^(2/3)
#   start: a state of the same cell at another density (scale.py) or a state from theory (../theory/start.py)
# 14 electrons, 16000 samples, 400000 energy samples: about 7 minutes on 4 cores. Writes name.txt, name.log and name.e.
set -e
here=$(dirname "$0"); cell="$1 $2"; name=$4; samples=$5
read -r _ _ down _ <<< "$1"
terms=U,Y,S,T,L; [ "$down" = 0 ] && terms=U,Y,S,T
{
  "$here/train" $cell "$3" "$name.txt" 1 "$samples" U,Y 1 11 100 2
  "$here/train" $cell "$name.txt" "$name.txt" 2 "$samples" $terms 1 12 100 2
  "$here/train" $cell "$name.txt" "$name.txt" 3 $((3 * samples / 2)) $terms,3v,3a 1 13 100 2
} > "$name.log" 2>&1
"$here/energy" $cell "$name.txt" "$6" 21 > "$name.e"
