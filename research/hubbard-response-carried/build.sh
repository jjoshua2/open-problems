cd "$(dirname "$0")"; LIB="/usr/local/lib/python3.13/dist-packages/numpy.libs/libscipy_openblas64_-f48b354e.so"; X="-O3 -march=native -mprefer-vector-width=512 -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -std=c++17"; L="$LIB -Wl,-rpath,$(dirname $LIB)"
g++ $X hubbf.cpp $L -o libhubbf.so & g++ $X pbf.cpp $L -o libpbf.so & g++ $X loc.cpp $L -o libloc.so & g++ $X fast.cpp $L -o libfast.so & 
g++ -DFTYPE=float $X fast2.cpp $L -o libf2float.so & g++ -DFTYPE=double $X fast2.cpp $L -o libf2double.so & g++ $X joint.cpp $L -o libjoint.so & wait
