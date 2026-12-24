cd /home/claude/rs
python3 -u rmeas.py r/f132.npz r/L132.npz 4132 128 256 100 > r/L132.log 2>&1
python3 -u rmeas.py r/f120.npz r/L120.npz 4120 128 256 100 > r/L120.log 2>&1
for p in $(pgrep -f score_resume); do kill -CONT $p; done; touch r/q5.done
