cd /home/claude/rsr; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 PYTHONPATH=/home/claude/rold/qmbl-gas-rounds-spin/train:/home/claude/rold/qmbl-gas-rounds-spin
while pgrep -f "[s]creen.py fcc_274_P_137_137_40" >/dev/null; do sleep 5; done
../vver/bin/python starts_w.py tr/u40.npz 72 1800 > tr/crowd40.log 2>&1
