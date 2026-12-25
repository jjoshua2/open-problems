cd /home/claude/rs
[ -f r/T176.done ] || { python3 -u rfit.py --out r/T176 --cell 8,48,176 --anchor r/R44.npz --resp r/R44.npz --steps 24 --chunks 12 --per 48 --lr 0.08 --lr1 0.02 --save_min 3 --f32 >> r/T176.out 2>&1 && touch r/T176.done; }
[ -f r/f176.npz ] || python3 rfinal.py r/T176.npz 8 8,48,176 r/f176.npz > r/f176.log 2>&1
python3 -u rmeas.py r/f176.npz r/mf176.npz 3176 128 128 100 >> r/mf176.log 2>&1
touch r/q8.done
