cd /home/claude/rs
[ -f r/V176.done ] || { python3 -u rfit.py --out r/V176 --cell 8,48,176 --anchor r/U176.npz --resp r/U176.npz --steps 10 --chunks 4 --per 48 --lr 0.06 --lr1 0.015 --hold 0.5 --shift 0.03 --save_min 0 --seed 3 --f32 >> r/V176.out 2>&1 && touch r/V176.done; }
[ -f r/h176.npz ] || python3 rfinal.py r/V176.npz 8 8,48,176 r/h176.npz > r/h176.log 2>&1
