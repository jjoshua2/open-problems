#!/bin/bash
# rows of the carried state: make it, then 8,192 own samples. Two copies may run; everything resumes.
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=2 OMP_WAIT_POLICY=passive OPENBLAS_NUM_THREADS=1; P="nice -n 1 /home/claude/vver/bin/python"; cd /home/claude/rounds/w
declare -A I=([184a]=fcc_184_P_115_69 [232]=fcc_232_P_145_87 [152]=fcc_152_P_133_19 [188]=fcc_188_P_141_47 [184b]=fcc_184_P_161_23 [140]=fcc_140_P_105_35 [244]=fcc_244_P_183_61 [216]=fcc_216_P_189_27)
row(){ local c=$1 d=$2; [ -f o$1_$2.json ] && return 1; mkdir lock_$c.$d 2>/dev/null || return 1
 [ -f f${c}_$d.npz ] || $P fast.py $c ${I[$c]} $d $PWD/f${c}_$d.npz > f${c}_$d.log 2>&1; $P own2.py f${c}_$d.npz 8192 o${c}_$d.json 41 >> o${c}_$d.log 2>&1; rmdir lock_$c.$d; return 0; }
while true; do g=0; while read c d; do row $c $d && { g=1; break; }; done < rows.txt; [ $g = 1 ] || sleep 30; done
