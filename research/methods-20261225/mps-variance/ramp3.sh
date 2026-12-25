#!/bin/bash
# ramp3.sh Lx Ly holes "sizes": exact energy and variance after each bond dimension (energy only above 400)
cd /tmp/mv; Lx=$1; Ly=$2; h=$3; I=/tmp/mv/i_${Lx}x${Ly}_h$h.json; D=""
for d in $4; do D=${D:+$D,}$d
 /tmp/r4 /tmp/b2-venv/bin/python -u run.py $Lx $Ly 0.4 $h $D 4 /tmp/mv/st ysnake 12 6 2>&1 | grep DONE | sed "s/^/$d /"
 [ $d -le 400 ] || continue
 /tmp/r4 /tmp/b2-venv/bin/python -u export.py $Lx $Ly 0.4 $h /tmp/mv/s_${Lx}x${Ly}_$d.h5 ysnake /tmp/mv/st >/dev/null 2>&1
 /tmp/r4 /tmp/qmbl-tenpy-venv/bin/python var.py /tmp/mv/s_${Lx}x${Ly}_$d.h5 $I 2>&1 | grep path
done; echo RAMPDONE
