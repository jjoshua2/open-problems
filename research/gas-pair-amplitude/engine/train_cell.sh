#!/bin/bash
# Trains one cell from a start file and measures its energy.
# usage: train_cell.sh "sc 7 7 0.9" "24 24 6 6 3 4" start.txt name samples energy_samples [steps]
#   cell: lattice (sc, bcc, fcc), electrons of each spin, rs
#   ranges: largest |G|^2 of U, Y, S, T and the three-electron terms, highest lift, in units of (2 pi)^2 / volume^(2/3)
#   start: a state from theory with the same ranges (../theory/derive.py) or a state of the same cell at another density (scale.py)
# 14 electrons, 36000 samples, 400000 energy samples: about 10 minutes on 4 cores. Writes name.txt, name.log and name.e.
set -e
here=$(dirname "$0"); cell="$1 $2"
read -r _ _ down _ <<< "$1"
terms=U,Y,S,T,L,3v,3a; [ "$down" = 0 ] && terms=U,Y,S,T,3v,3a
"$here/train" $cell "$3" "$4.txt" "${7:-3}" "$5" $terms 1 13 100 2 > "$4.log" 2>&1
"$here/energy" $cell "$4.txt" "$6" 21 > "$4.e"
