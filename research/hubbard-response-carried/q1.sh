cd /home/claude/rs
[ -f r/R44.done ] || { python3 -u rfit.py --out r/R44 --cell 6,16,44 --anchor G1.npz --steps 60 --chunks 24 --per 64 --lr 0.08 --lr1 0.02 > r/R44.out 2>&1 && touch r/R44.done; }
[ -f r/S6.done ] || { python3 -u afit.py --out r/S6 --lam 6 --cells "6,24,60,6144" --steps 80 --lr 0.1 --lr1 0.02 --shift 0.1 --save_min 3 > r/S6.out 2>&1 && touch r/S6.done; }
[ -f r/R60.done ] || { python3 -u rfit.py --out r/R60 --lam 6 --cell 6,24,60 --anchor r/S6.npz --steps 60 --chunks 24 --per 48 --lr 0.08 --lr1 0.02 > r/R60.out 2>&1 && touch r/R60.done; }
