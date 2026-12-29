# Use in a fresh copy. Leave the archive and any previous runs intact.
set -eu
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
export JAX_ENABLE_X64=true PYTHONUNBUFFERED=1
python bootstrap.py "$@"
(
  cd sp
  g++ -O3 -fno-math-errno -march=native -fopenmp -shared -fPIC pair.cpp -o libpair.so
  python add_bonds.py
  g++ -O3 -march=native -fno-math-errno -fopenmp -shared -fPIC bonds.cpp -o bonds.so
  bash samples.sh
)
(
  cd hu
  bash hrun.sh
  python gradient.py
  bash drun.sh
)
python project.py 64 96 8 4
python diagonal.py
(
  cd sp
  bash trial.sh
  bash bridge.sh
  bash half.sh
  bash half96.sh
)
python assess.py
python diagnostic.py
bash candidate.sh 64
bash candidate.sh 96
python summarize.py
(cd hu; python check_filter.py 8; python check_filter.py 4)
