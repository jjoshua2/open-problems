#!/bin/bash
# after rs 2 in pq2.sh: full checks of 66 electrons at rs 5, then 162 electrons at rs 1 with 16,384 samples a run
export PATH=/home/claude/vver/bin:$PATH OMP_NUM_THREADS=4; cd /home/claude/pa3; E=/home/claude/pa3/research/gas-pair-amplitude/engine; Q="67 67 34 34 8 10"; W=qmbl-heg3d-pair-amplitude/weights; t(){ date +%H:%M; }
st(){ [ -s out/state_sc_33_$1.txt ] || (cd research/gas-pair-amplitude/collective; ./cell.sh sc 33 $1 "67 34 10 8" /home/claude/pa3/out 4000 law.txt); d=$W/sc_66_P_33_33_$1; mkdir -p $d; python qmbl-heg3d-pair-amplitude/pack.py out/state_sc_33_$1.txt $d/params.npz 67 33 sc; echo "rs $1 state $(t)"; }
v(){ [ -s out/v_$1_$2.json ] || python pvscore.py out/v_$1_$2.json sc_66_P_33_33_$1 out/state_sc_33_$1.txt "$Q" $3 $4 65536 64 >> out/v_$1_$2.log 2>&1; echo "$1 $2 done $(t)"; }
c(){ grep -q trapped out/crowd_$1.log 2>/dev/null || python pcrowd.py sc_66_P_33_33_$1 out/state_sc_33_$1.txt "$Q" 96 > out/crowd_$1.log 2>&1; echo "crowd $1 $(t)"; }
until grep -q "^2 s2 done" pq2.log; do sleep 10; done; pkill -f "bash ./pq2.sh"; pkill -f "engine/energy sc 33 33 5"; sleep 1
st 5; v 5 s1 105 first; c 5; v 5 s2 206 second
Q="122 122 50 50 15 17"; F=out/state_sc_81_1.txt; [ -s $F ] || cp out162/law_sc_81_1.txt $F; d=$W/sc_162_P_81_81_1; mkdir -p $d; python qmbl-heg3d-pair-amplitude/pack.py $F $d/params.npz 122 81 sc
w(){ [ -s out/v162_1_$1.json ] || python pvscore.py out/v162_1_$1.json sc_162_P_81_81_1 $F "$Q" $2 $3 16384 16 >> out/v162_1_$1.log 2>&1; echo "162 $1 done $(t)"; }
w s1 301 first; grep -q trapped out/crowd_162.log 2>/dev/null || python pcrowd.py sc_162_P_81_81_1 $F "$Q" 48 > out/crowd_162.log 2>&1; echo "crowd 162 $(t)"; w s2 402 second
