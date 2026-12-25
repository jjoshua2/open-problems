cd /home/claude/cs; P=/home/claude/venv/bin/python
$P -u facm.py R44.npz 8 16,16,118 7 16 0 1.0 1.3 > r/c118.log 2>&1
$P -u facm.py R44.npz 8 16,16,120 7 16 0 1.0 1.3 > r/c120.log 2>&1
$P -u facm.py R44.npz 8 16,16,116 7 16 0 1.3 > r/c116.log 2>&1
touch r/q16.done
