cd /home/claude/rs; O="--steps 20 --chunks 16 --per 48 --lr 0.08 --lr1 0.02 --save_min 3"
[ -f r/T132.done ] || { python3 -u rfit.py --out r/T132 --cell 6,48,132 --anchor r/R44.npz --resp r/R44.npz $O >> r/T132.out 2>&1 && touch r/T132.done; }
[ -f r/T120.done ] || { python3 -u rfit.py --out r/T120 --lam 6 --cell 6,48,120 --anchor r/R60.npz --resp r/R60.npz $O >> r/T120.out 2>&1 && touch r/T120.done; }
for n in 132 120; do [ -f r/f$n.npz ] || python3 rfinal.py r/T$n.npz $([ $n = 120 ] && echo 6 || echo 8) 6,48,$n r/f$n.npz > r/f$n.log 2>&1; python3 -u rmeas.py r/f$n.npz r/mf$n.npz 3$n 128 64 > r/mf$n.log 2>&1; done
touch r/q3.done
