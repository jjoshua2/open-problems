export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
for r in $1; do until ../vver/bin/python fresh.py $r 4096; do sleep 5; done; done
