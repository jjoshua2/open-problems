#!/bin/bash
# cellx.sh CELL DT ITERS SEED1 SEED2 [SAMPLES] : add shell-dependent orbitals and up-down pair excitations to the trained state t<CELL>b.npz, averaged Gauss-Newton steps, crowded tests, export, two full runs. Every stage resumes or is skipped.
cd /home/claude/ib/x; export OPENBLAS_NUM_THREADS=1 EXT=4,16; PY=/home/claude/vver/bin/python; c=$1; export INST=inst$c.json; mkdir -p sc; T=x$c; NW=${6:-2048}
# no trained state yet: carry the 58-electron one at the same density and take 6 small first steps (base form)
if [ ! -f t${c}b.npz ]; then n=${c%b*}; rs=${c#*b}; h=$((n/2)); K=11; [ $n = 114 ] && K=14; ( cd ../m; unset EXT; [ -f s$c.npz ] || NDEV=1 $PY resize.py p58_$rs.npz 29 29 $rs $h $h $K s$c.npz > t$c.resize 2>&1
 I=""; [ -f t${c}w.npz ] || I="--init s$c.npz"; $PY vmc.py t${c}w --cfg "{\"nup\":$h,\"ndn\":$h,\"layers\":3,\"K\":$K,\"npw\":6,\"rs\":$rs.0}" $I --useavg 0 --nw $NW --iters 6 --burn 160 --nst 10 --floor .2 --tmax 30000 --dtau .7 --decay 20 --mc .8 --mu 0 --lam 2e-2 --lam0 .1 --clip .2 >> t${c}w.log 2>&1 && cp t${c}w.npz ../x/t${c}b.npz ); fi
[ -f $T.trained ] || { $PY newt.py $T --init t${c}b.npz --iters $3 --nw $NW --gam .97 --gmax .97 --dt $2 --lam .1 --floor .1 >> $T.log 2>&1 && touch $T.trained; }
[ -f $T.pocket ] || { $PY pocket.py $T.npz > $T.pocket.tmp 2>&1 && mv $T.pocket.tmp $T.pocket; }
[ -f $T.crowd ] || { $PY crowd.py $T.npz 400 > $T.crowd.tmp 2>&1 && mv $T.crowd.tmp $T.crowd; }
[ -f params_$c.npz ] || NDEV=1 $PY export.py $T.npz params_$c.npz > $T.export 2>&1
[ -f sc/${c}_1.json ] || $PY score_fast.py params_$c.npz $4 sc/${c}_1.json > sc/${c}_1.log 2>&1
[ -f sc/${c}_2.json ] || $PY score_fast.py params_$c.npz $5 sc/${c}_2.json second > sc/${c}_2.log 2>&1
