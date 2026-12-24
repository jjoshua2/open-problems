cd /home/claude/rs; while [ ! -f r/q3.done ]; do sleep 5; done
for n in 132 120; do [ -f r/lpcheck_$n.txt ] || bash pack.sh $n r/f$n.npz > r/pack_$n.log 2>&1; [ -f r/starts_$n.done ] || { python3 -u starts2.py r/f$n.npz > r/starts_$n.log 2>&1; touch r/starts_$n.done; }; done
P=/home/claude/rs/pkg
[ -f r/sc_132_1.json ] || bash off.sh $P/132 7130481 132_1
[ -f r/sc_120_1.json ] || bash off.sh $P/120 5920367 120_1
[ -f r/sc_132_2.json ] || bash off.sh $P/132 2847193 132_2 --second
[ -f r/sc_120_2.json ] || bash off.sh $P/120 8301759 120_2 --second
touch r/q4.done
