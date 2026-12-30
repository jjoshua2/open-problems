export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
while pgrep -f "[s]wap.py $1 4096" >/dev/null; do sleep 5; done
until ../vver/bin/python swap.py $2 4096; do sleep 5; done
