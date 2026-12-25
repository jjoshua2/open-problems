cd /home/claude/cs; P=/home/claude/venv/bin/python
while [ ! -f r/q19.done ]; do sleep 3; done
[ -f r/W118.done ] || { $P -u rfit.py --out r/W118 --lam 8 --cell 16,16,118 --anchor r/M118.npz --resp r/M118.npz --steps 14 --chunks 8 --per 48 --lr 0.05 --lr1 0.012 --hold 0.4 --save_min 3 >> r/W118.out 2>&1 && touch r/W118.done; }
[ -f r/fW118.npz ] || $P rfinal.py r/W118.npz 8 16,16,118 r/fW118.npz > r/fW118.log 2>&1
$P -u rmeas.py r/fW118.npz r/mW118.npz 35 128 64 > r/mW118.log 2>&1; touch r/q20.done
