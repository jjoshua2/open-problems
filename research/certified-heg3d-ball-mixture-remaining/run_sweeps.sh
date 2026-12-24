#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2
python -u multi_ball.py \
 '38:19:1:0.9,0.925,1,1.3,1.35,1.6,1.8,1.9,2,2.1,2.3,2.4' \
 '66:33:1:0.9,0.925,1,1.3,1.35,1.6,1.8,1.9,2,2.1,2.3,2.4' \
 '114:57:1:0.9,0.925,1,1.3,1.35,1.6,1.8,1.9,2,2.1,2.3,2.4' \
 '162:81:1:0.9,0.925,1,1.3,1.35,1.6,1.8,1.9,2,2.1,2.3,2.4' > screen.log
python -u refine.py > refine.log
python -u norm_refine.py > norm_refine.log
python make_table.py screen.log refine.log norm_refine.log
python -u replay.py > replay.log
for N in 38 66 114 162; do python audit_norm_geometry.py "$N" > "audit_norm_geometry_$N.log"; done
