#!/bin/sh
# square 6x6 sweep, one after another
for j in 0 0.2 0.3 0.4 0.45 0.55 0.6 0.7; do python3 fam.py square 6x6 $j 100 3000 12; done
