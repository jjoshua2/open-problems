#!/bin/bash
. ./lib.sh
export LAM=1e-8
r h130_100 65:65 100 runs/x100i.npz 120 1000 30 4 5.8
r h130_50 65:65 50 runs/g130_50.npz 60 600 30 4 3.2
