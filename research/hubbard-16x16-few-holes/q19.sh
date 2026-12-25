cd /home/claude/cs; P=/home/claude/venv/bin/python
while [ ! -f r/q18.done ]; do sleep 3; done
[ -f r/U120.done ] || { $P -u rfit.py --out r/U120 --lam 8 --cell 16,16,120 --anchor r/V60.npz --resp r/V60.npz --steps 14 --chunks 8 --per 48 --lr 0.05 --lr1 0.012 --hold 0.4 --save_min 3 >> r/U120.out 2>&1 && touch r/U120.done; }
[ -f r/fU120.npz ] || $P rfinal.py r/U120.npz 8 16,16,120 r/fU120.npz > r/fU120.log 2>&1
$P -u rmeas.py r/fU120.npz r/mU120.npz 34 128 64 > r/mU120.log 2>&1; touch r/q19.done
