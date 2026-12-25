#!/bin/bash
# ramp.sh Lx Ly holes ; exact energy and variance of the state after each bond dimension
cd /tmp/mv; Lx=$1; Ly=$2; h=$3; I=/tmp/qmbl-verifier-impurity-mps/instances/tJ/rectangular-${Lx}x${Ly}_$((Lx*Ly))_O_h${h}_J0.4.json; D=""
for d in $4; do D=${D:+$D,}$d
 /tmp/r4 /tmp/b2-venv/bin/python -u run.py $Lx $Ly 0.4 $h $D 4 /tmp/mv/st ysnake 12 6 2>&1 | tail -3
 /tmp/r4 /tmp/b2-venv/bin/python -u export.py $Lx $Ly 0.4 $h /tmp/mv/s_${Lx}x${Ly}_$d.h5 ysnake /tmp/mv/st 2>&1 | tail -2
 /tmp/r4 /tmp/qmbl-tenpy-venv/bin/python var.py /tmp/mv/s_${Lx}x${Ly}_$d.h5 $I
done
