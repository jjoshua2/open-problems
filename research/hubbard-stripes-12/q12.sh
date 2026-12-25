cd /home/claude/cs; P=/home/claude/venv/bin/python
[ -f r/R66.done ] || { $P -u rfit.py --out r/R66 --lam 12 --cell 6,24,66 --anchor r/S12.npz --steps 60 --chunks 24 --per 48 --lr 0.08 --lr1 0.02 --save_min 3 >> r/R66.out 2>&1 && touch r/R66.done; }

touch r/q12.done
