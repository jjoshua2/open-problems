#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2
python -u multi_ball.py '7:7:1.2:0.9,0.925,1,1.3,1.35,1.6,1.8,1.9,2,2.1,2.3,2.4' '19:19:1.2:0.9,0.925,1,1.3,1.35,1.6,1.8,1.9,2,2.1,2.3,2.4' '27:27:1.2:0.9,0.925,1,1.3,1.35,1.6,1.8,1.9,2,2.1,2.3,2.4' > screen.log
python -u refine.py > refine.log
python make_table.py screen.log refine.log
python replay.py > replay.log
for N in 7 19 27; do python audit_norm_geometry.py "$N" > "audit_norm_geometry_$N.log"; done
python audit_ball.py > audit_ball.log
