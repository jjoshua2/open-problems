cd /home/claude/rs; while [ ! -f r/R60.done ]; do sleep 5; done
[ -f r/c132.npz ] || python3 -u rcarry.py r/R44.npz 8 6,48,132 r/c132.npz 16 11 > r/c132.log 2>&1
[ -f r/c120.npz ] || python3 -u rcarry.py r/R60.npz 6 6,48,120 r/c120.npz 16 12 > r/c120.log 2>&1
python3 -u rmeas.py r/c132.npz r/mc132.npz 21 128 64 > r/mc132.log 2>&1
python3 -u rmeas.py r/c120.npz r/mc120.npz 22 128 64 > r/mc120.log 2>&1
touch r/q2.done
