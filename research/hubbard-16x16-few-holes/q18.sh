cd /home/claude/cs; P=/home/claude/venv/bin/python
while [ ! -f r/q17.done ]; do sleep 5; done
[ -f r/V60.done ] || { $P -u rfit.py --out r/V60 --lam 8 --cell 8,16,60 --anchor R44.npz --resp R44.npz --steps 40 --chunks 16 --per 48 --lr 0.08 --lr1 0.02 --save_min 3 >> r/V60.out 2>&1 && touch r/V60.done; }
$P -u facm.py r/V60.npz 8 16,16,120 7 24 1.0 > r/cV120.log 2>&1
touch r/q18.done
