#!/bin/bash
cd /workspace/x_heg3d_small_dense/wt/research/x-heg3d-small-dense/runs
E=../../gas-pair-amplitude/engine
OMP_NUM_THREADS=1 nice -n 19 $E/energy sc 7 0 20 80 80 12 12 8 0 sc7p_rs20_wide_t.txt 200000 2 >> indep_sc7_wide.txt 2>&1
for rs in 50 100; do for s in 1 2; do OMP_NUM_THREADS=1 nice -n 19 $E/energy sc 7 0 $rs 80 80 12 12 8 0 sc7p_rs${rs}_wide_t.txt 200000 $s >> indep_sc7_wide.txt 2>&1; done; done
echo DONE >> indep_sc7_wide.txt
