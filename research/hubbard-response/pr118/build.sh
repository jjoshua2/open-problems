cd "$(dirname "$0")"; LIB=$(ls /home/claude/vver/lib/python3.12/site-packages/numpy.libs/libscipy_openblas64_*.so)
g++ -O3 -march=native -mprefer-vector-width=512 -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -std=c++17 sbf.cpp "$LIB" -Wl,-rpath,"$(dirname "$LIB")" -o libsbf.tmp.so && mv libsbf.tmp.so libsbf.so
