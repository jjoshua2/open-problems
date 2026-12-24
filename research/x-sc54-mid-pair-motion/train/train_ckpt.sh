#!/bin/bash
# train_ckpt.sh rs iters samples damp : damped training of Claude's trainer from the theory state, ranges 74 74 12 12 7 4, all groups.
# Claude's trainer rewrites its output file after every step; a watcher copies it to ckpt/<tag>_step<k>.txt whenever it changes.
D=/workspace/x_sc54_mid/wt/research/x-sc54-mid-pair-motion; C=$D/train/ckpt; mkdir -p $C
export OMP_NUM_THREADS=1; echo 1000 > /proc/self/oom_score_adj
rs=$1; it=$2; n=$3; damp=$4; tag=rs${rs}_d${damp}
out=$C/${tag}.txt; rm -f $out
( k=0; last=""; while [ ! -f $C/${tag}.done ]; do if [ -s $out ]; then h=$(md5sum $out | cut -c1-32); if [ "$h" != "$last" ]; then sleep 1; cp $out $C/${tag}_step${k}.txt; k=$((k+1)); last=$h; fi; fi; sleep 2; done; [ -s $out ] && cp $out $C/${tag}_final.txt ) &
W=$!
nice -n 19 $D/gas-pair-amplitude/engine/train sc 27 27 $rs 74 74 12 12 7 4 $D/states/sc54_rs$rs.txt $out $it $n U,Y,S,T,L,3v,3a $damp 3 > $C/${tag}.log 2>&1
sleep 4; touch $C/${tag}.done; wait $W; echo TRAINED $tag $(date)
