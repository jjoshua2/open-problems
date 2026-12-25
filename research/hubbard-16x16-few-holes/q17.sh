cd /home/claude/cs; P=/home/claude/venv/bin/python
while pgrep -f "facm.py R44" >/dev/null; do sleep 3; done
[ -f r/U118.done ] || { $P -u rfit.py --out r/U118 --lam 8 --cell 16,16,118 --anchor R44.npz --resp R44.npz --steps 16 --chunks 8 --per 32 --lr 0.06 --lr1 0.015 --hold 0.3 --save_min 3 >> r/U118.out 2>&1 && touch r/U118.done; }
[ -f r/fU118.npz ] || $P rfinal.py r/U118.npz 8 16,16,118 r/fU118.npz > r/fU118.log 2>&1
$P -u rmeas.py r/fU118.npz r/mU118.npz 33 128 48 > r/mU118.log 2>&1; touch r/q17.done
