cd /home/claude/runs; F=../bf/research/hubbard-backflow/jfit.py; M=../bf/research/hubbard-backflow/jmulti.py
T="--steps 24 --lr 0.05 --lr1 0.01 --shift 0.1 --save_min 3 --burn 60 --seed 5"; O="--steps 120 --lr 0.1 --lr1 0.02 --shift 0.1 --save_min 3 --seed 1"
[ -f G1.done ] || { python3 -u $F --out G1 --cells "6,16,44,12288" $O > G1.out 2>&1; touch G1.done; }
[ -f TA.done ] || { python3 -u $F --out TA --init A1.npz --cells "8,48,168,4096" $T > TA.out 2>&1; touch TA.done; }
[ -f TB.done ] || { python3 -u $F --out TB --init B1.npz --cells "8,48,168,4096" $T > TB.out 2>&1; touch TB.done; }
python3 -u $M 8,48,168 t_8-48-168.npz 201 128 64 150 A1.npz B1.npz TA.npz TB.npz >> t_8-48-168.log 2>&1
[ -f F1.done ] || { python3 -u $F --out F1 --cells "6,16,42,6144;6,16,44,6144" $O > F1.out 2>&1; touch F1.done; }
python3 -u $M 6,48,132 g_6-48-132.npz 202 128 64 150 A1.npz G1.npz F1.npz >> g_6-48-132.log 2>&1
python3 -u $M 6,48,126 g_6-48-126.npz 203 128 64 150 A1.npz G1.npz F1.npz >> g_6-48-126.log 2>&1
touch q3.done
