#!/bin/bash
# train_from.sh rs start.txt iters samples damp seed tag : Claude's trainer from a given start, ranges 74 74 12 12 7 4, all groups.
# A watcher copies the trainer output after every step to ckpt/<tag>_step<k>.txt.
D=/workspace/x_sc54_mid/wt/research/x-sc54-mid-pair-motion; C=$D/train/ckpt; mkdir -p $C
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; echo 1000 > /proc/self/oom_score_adj
rs=$1; st=$2; it=$3; n=$4; damp=$5; seed=$6; tag=$7
out=$C/${tag}.txt; rm -f $out $C/${tag}.done
( k=0; last=""; while [ ! -f $C/${tag}.done ]; do if [ -s $out ]; then h=$(md5sum $out | cut -c1-32); if [ "$h" != "$last" ]; then sleep 1; cp $out $C/${tag}_step${k}.txt; k=$((k+1)); last=$h; fi; fi; sleep 2; done; [ -s $out ] && cp $out $C/${tag}_final.txt ) &
W=$!
nice -n 19 $D/gas-pair-amplitude/engine/train sc 27 27 $rs 74 74 12 12 7 4 $st $out $it $n U,Y,S,T,L,3v,3a $damp $seed > $C/${tag}.log 2>&1
sleep 4; touch $C/${tag}.done; wait $W; echo TRAINED $tag $(date)
