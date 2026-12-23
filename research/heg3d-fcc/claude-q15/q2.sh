#!/bin/bash
. ./lib.sh
while pgrep -f q1.sh >/dev/null; do sleep 5; done
# keep improving the first row, then score it
r g130_50 65:65 50 runs/f130_50.npz 300 1000 12 4 3.2; s g130_50 65:65 50 101 256 10 4 3.2
v 130_50_s1 g130_50 65:65 50 1 first 65536 64
