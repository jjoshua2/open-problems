cd /home/claude/cs; P="nice -n 5 /home/claude/venv/bin/python"
[ -f r/V58.done ] || { $P -u rfit.py --out r/V58 --lam 8 --cell 8,16,58 --anchor R44.npz --resp R44.npz --steps 40 --chunks 16 --per 48 --lr 0.08 --lr1 0.02 --save_min 3 >> r/V58.out 2>&1 && touch r/V58.done; }
[ -f r/cV116.log ] || $P -u facm.py r/V58.npz 8 16,16,116 7 24 1.0 > r/cV116.log 2>&1
[ -f r/U116.done ] || { $P -u rfit.py --out r/U116 --lam 8 --cell 16,16,116 --anchor r/V58.npz --resp r/V58.npz --steps 14 --chunks 8 --per 48 --lr 0.05 --lr1 0.012 --hold 0.4 --save_min 3 >> r/U116.out 2>&1 && touch r/U116.done; }
[ -f r/fU116.npz ] || $P rfinal.py r/U116.npz 8 16,16,116 r/fU116.npz > r/fU116.log 2>&1
$P -u rmeas.py r/fU116.npz r/mU116.npz 37 128 64 > r/mU116.log 2>&1
$P -u rmeas.py r/fB118.npz r/mB118.npz 36 128 96 > r/mB118.log 2>&1
touch r/q24.done
