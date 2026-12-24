#!/bin/bash
# train.sh rs : one 14-electron cell of the pair-amplitude state (../gas-pair-amplitude), starting from the finished state at rs 4 (states/sc14_rs4.txt).
# Gentler than train_cell.sh there, whose larger steps ran off at rs 4: half steps and a ridge of 0.1 for all parameters that move the zeros.  Run in an empty folder.
set -e; r=$1; h=$(cd "$(dirname "$0")"; pwd); E=$h/../gas-pair-amplitude/engine; c="7 7 $r 24 24 6 6 3 4 4"  # the command line of commit 3da4a4ef of ../gas-pair-amplitude, which trained these states; newer versions start with the lattice
awk -v f="$(python3 -c "print(($r/4)**0.7)")" '/^#/ {print; next} {$NF = sprintf("%.12g", $NF * f); print}' $h/states/sc14_rs4.txt > s$r.txt
$E/train $c s$r.txt a$r.txt 2 20000 U,Y 0.7 11 100 4
$E/train $c a$r.txt b$r.txt 3 40000 U,Y,S,T,L 0.5 12 100 4 0.1
$E/train $c b$r.txt c$r.txt 4 50000 U,Y,S,T,3v,3a,L 0.5 13 100 4 0.1
