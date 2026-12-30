set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=8
for n in 96 108; do
  python sample.py $n $((392000+n)) 48 640 train$n
done
