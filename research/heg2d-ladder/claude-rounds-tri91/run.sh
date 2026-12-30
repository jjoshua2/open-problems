cd /home/claude/cr57/train; export JAX_PLATFORMS=cpu JAX_ENABLE_X64=true OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 VERIFIER=/home/claude/ver291 VERIFIER_PYTHON=/home/claude/vver/bin/python
exec nice -n 5 /home/claude/vver/bin/python -u cell.py $1 /home/claude/qmbl/data/HEG2D/$2.json /home/claude/rl/$3 --liquid --iters ${ITERS:-40} --nw 2048 --own 65536 --seeds ${SEEDS:-7701,7702} --until ${4:-own}
