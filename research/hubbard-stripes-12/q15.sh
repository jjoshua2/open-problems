cd /home/claude/cs; P=/home/claude/venv/bin/python
while pgrep -f "rmeas.py r/f12.npz" >/dev/null; do sleep 5; done
[ -f r/T12b.npz ] || cp r/T12.npz r/T12b.npz
[ -f r/T12b.done ] || { $P -u rfit.py --out r/T12b --lam 12 --cell 8,48,176 --anchor r/R66.npz --resp r/R66.npz --steps 40 --chunks 8 --per 32 --lr 0.08 --lr1 0.02 --save_min 3 >> r/T12b.out 2>&1 && touch r/T12b.done; }
[ -f r/f12b.npz ] || $P rfinal.py r/T12b.npz 12 8,48,176 r/f12b.npz > r/f12b.log 2>&1
$P -u rmeas.py r/f12b.npz r/mf12b.npz 32 128 64 > r/mf12b.log 2>&1; touch r/q15.done
