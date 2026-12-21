#!/usr/bin/env bash
# From research/heg-periodic-fields in a disposable checkout
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
mkdir -p ../banks cycles/data
bash build.sh
bash return/build.sh
bash unified/build.sh
bash nodes/build.sh
bash modes/build.sh fund dress fastmode
python cycles/extend.py
sed 's/C e=.01\*ph/C e=trial[154]*ph/' modes/mala.cpp >cycles/size.cpp
for file in ext size;do
 g++ -I. -O3 -march=native -fopenmp -fPIC -shared -fno-math-errno cycles/$file.cpp -o cycles/$file.so
done
if [ "${1:-}" != --full ]; then exit 0; fi
for item in 14_90 14_30 26_30 14_60;do
 PYTHONPATH=cycles python -c "from iterate import initial; initial('$item')"
done
python cycles/iterate.py 14_90 14_30 14_60 26_30
python cycles/test.py 14_90-1 14_30-1 14_60-1 26_30-1 14_90-2 14_30-2 14_30-3
python cycles/repeat.py 26_30-1 14_30-2
python cycles/search.py 14_90 14_30
PYTHONPATH=cycles python -c "import search; search.run('14_30',3)"
python cycles/phase.py 14_30 14_60 14_90 26_30
python cycles/big.py 114_10 74_20
cp cycles/pinned/g*.npz ../
python cycles/compare_new.py 14_60-1 14_90-1 14_90-2
python cycles/triangle.py 26_30 14_90 14_60 14_30 14_30-2 14_60-1 14_90-1
python cycles/confirm_tri.py
