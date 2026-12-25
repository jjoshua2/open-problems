cd /home/claude/cs; P=/home/claude/venv/bin/python
[ -f r/B118.done ] || { nice -n 5 $P -u rfit.py --out r/B118 --lam 8 --cell 16,16,118 --anchor r/A118.npz --resp r/A118.npz --steps 10 --chunks 8 --per 96 --lr 0.05 --lr1 0.01 --hold 0.4 --seed 3 --save_min 3 >> r/B118.out 2>&1 && touch r/B118.done; }
[ -f r/fB118.npz ] || $P rfinal.py r/B118.npz 8 16,16,118 r/fB118.npz > r/fB118.log 2>&1
nice -n 5 $P -u rmeas.py r/fB118.npz r/mB118.npz 36 128 96 > r/mB118.log 2>&1; touch r/q23.done
