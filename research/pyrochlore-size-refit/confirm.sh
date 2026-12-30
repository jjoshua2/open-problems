set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=8
sha256sum -c freeze.sha256
sha256sum -c ablation.sha256
for k in 1 2;do
  for n in 96 108;do
    python sample.py $n $((395000+1000*k+n)) 64 384 confirm$k-$n
  done
done
python confirm.py
