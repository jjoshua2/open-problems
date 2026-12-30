set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=8
sha256sum -c freeze.sha256
for k in 1 2; do
  for n in 96 108;do
    python sample.py $n $((392000+1000*k+n)) 64 768 test$k-$n
  done
done
