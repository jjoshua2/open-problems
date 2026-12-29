# Run in transfer/. Use the exact implementation from the parent experiment.
set -eu
for name in pair.cpp pair.py cells.py fit.py opt.py second.py two.py
do
 if [ ! -e "$name" ]; then ln -s "../code/$name" "$name"; fi
 cmp "$name" "../code/$name"
done
if [ ! -e libpair.so ]; then
 g++ -O3 -fno-math-errno -march=native -fopenmp -shared -fPIC pair.cpp -o libpair.so
fi
bash build.sh
mkdir -p out checks
