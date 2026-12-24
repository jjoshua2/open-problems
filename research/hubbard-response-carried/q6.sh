cd /home/claude/rs; P=/home/claude/rs/pkg
while pgrep -f "rmeas.py r/f132" >/dev/null; do sleep 3; done
python3 -u rmeas.py r/f132.npz r/L132.npz 4132 128 256 100 >> r/L132.log 2>&1
python3 -u rmeas.py r/f120.npz r/L120.npz 4120 128 256 100 >> r/L120.log 2>&1
touch r/q5.done
( [ -f r/sc_132_1.json ] || taskset -c 0,1 bash off.sh $P/132 7130481 132_1; [ -f r/sc_132_2.json ] || taskset -c 0,1 bash off.sh $P/132 2847193 132_2 --second ) &
( [ -f r/sc_120_1.json ] || taskset -c 2,3 bash off.sh $P/120 5920367 120_1; [ -f r/sc_120_2.json ] || taskset -c 2,3 bash off.sh $P/120 8301759 120_2 --second ) &
wait; touch r/q6.done
