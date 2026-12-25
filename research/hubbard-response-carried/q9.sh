cd /home/claude/rs
[ -f r/U176.done ] || { python3 -u rfit.py --out r/U176 --cell 8,48,176 --anchor r/T176.npz --resp r/T176.npz --steps 10 --chunks 4 --per 112 --lr 0.045 --lr1 0.015 --hold 0.3 --shift 0.03 --save_min 3 --seed 2 --f32 >> r/U176.out 2>&1 && touch r/U176.done; }
[ -f r/g176.npz ] || python3 rfinal.py r/U176.npz 8 8,48,176 r/g176.npz > r/g176.log 2>&1
python3 -u rmeas.py r/g176.npz r/mg176.npz 5176 128 192 150 >> r/mg176.log 2>&1
touch r/q9.done
