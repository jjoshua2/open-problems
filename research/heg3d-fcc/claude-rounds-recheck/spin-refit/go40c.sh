cd /home/claude/rsr; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4
while pgrep -f "[f]rozen.py tr/u40" >/dev/null; do sleep 2; done
../vver/bin/python frozen2.py u40 tr/u40.npz 2607 302352 > tr/g40.log 2>&1
