cd /home/claude/pk
for t in 120_1 120_2 118_1 116_1 118_2 116_2; do n=${t%_*}; s=${t#*_}; while pgrep -f "score_resume.py" >/dev/null; do sleep 5; done; while [ ! -f pkg/$n/ready ]; do sleep 10; done; grep -q "exit 0" r/sc_$t.log 2>/dev/null || bash off.sh /home/claude/pk/pkg/$n $s $t; done
touch r/q22.done
