cd /home/claude/tr; while [ ! -f t50.it14.npz ] || pgrep -f "starts.py cr/t40.npz 72 5120" > /dev/null; do sleep 5; done; cp t50.it14.npz cr/t50.npz
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 OMP_WAIT_POLICY=passive nice -n 5 /home/claude/vver/bin/python ../rold/qmbl-gas-rounds-spin/train/starts.py cr/t50.npz 72 1800 > crowd50.log 2>&1
