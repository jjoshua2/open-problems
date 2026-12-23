#!/bin/sh
export OMP_NUM_THREADS=1
(for j in 0.3 0.35 0.4 0.45 0.5; do python3 fam.py hcj23 4x4 $j 60 2000 12; done; for j in 0.35 0.4 0.45 0.5; do python3 fam.py hcj23 6x6 $j 50 2000 8; done) &
(for j in 0.2 0.3 0.4 0.5; do python3 fam.py sqj3 6x6 $j 60 2000 12; done; for j in 0.25 0.3 0.35 0.4 0.45; do python3 fam.py sqj3 8x8 $j 50 2000 8; done) &
wait
