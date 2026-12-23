#!/bin/sh
export OMP_NUM_THREADS=2
for j in 0.1 0.15 0.2 0.25 0.3 0.35; do python3 fam.py honeycomb 4x4 $j 100 3000 12; done
for j in 0 0.05 0.1 0.15 0.2; do python3 fam.py triangular 6x6 $j 100 3000 16; done
for j in 0 0.1 0.2 0.3; do python3 fam.py kagome 4x4 $j 80 3000 12; done
for j in 0.15 0.2 0.25 0.3; do python3 fam.py honeycomb 6x6 $j 80 3000 12; done
for j in 0.4 0.45 0.5 0.55; do python3 fam.py square 8x8 $j 80 3000 12; done
