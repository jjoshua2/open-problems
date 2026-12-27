#!/bin/bash
# usage: PY=python3 bash build.sh   (needs ../hubbard-backflow/build.sh first)
cd "$(dirname "$0")"
LIB=$(${PY:-python3} -c "import numpy,glob,os;print(glob.glob(os.path.join(os.path.dirname(numpy.__file__),\"..\",\"numpy.libs\",\"libscipy_openblas64_*.so\"))[0])")
g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC lat.cpp -o lat.so
g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC -std=c++17 ext.cpp -o libext.so
g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC -std=c++17 big.cpp "$LIB" -Wl,-rpath,"$(dirname "$(realpath "$LIB")")" -o libbig.so

g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC -std=c++17 dress.cpp "$LIB" -Wl,-rpath,"$(dirname "$(realpath "$LIB")")" -o libdress.so
