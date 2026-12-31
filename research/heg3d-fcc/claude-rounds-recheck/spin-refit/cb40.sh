cd /home/claude/rsr; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 PYTHONPATH=/home/claude/rold/qmbl-gas-rounds-spin/train:/home/claude/rold/qmbl-gas-rounds-spin
../vver/bin/python starts_big.py tr/u40.npz 32 5120 > tr/crowd40b.log 2>&1
