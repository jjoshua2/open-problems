cd "$(dirname "$0")"; LIB=/usr/local/lib/python3.13/site-packages/numpy/../numpy.libs/libscipy_openblas64_-f48b354e.so
for f in ${@:-hubbf pbf}; do g++ -O3 -march=native -mprefer-vector-width=512 -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -std=c++17 $f.cpp "$LIB" -Wl,-rpath,"$(dirname "$LIB")" -o lib$f.tmp.so && mv lib$f.tmp.so lib$f.so; done
for f in resp loc; do g++ -DRT=float -O3 -march=native -mprefer-vector-width=512 -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -std=c++17 $f.cpp "$LIB" -Wl,-rpath,"$(dirname "$LIB")" -o lib${f}32.so; done
g++ -O3 -march=native -mprefer-vector-width=512 -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -std=c++17 fast.cpp "$LIB" -Wl,-rpath,"$(dirname "$LIB")" -o libfast.tmp.so && mv libfast.tmp.so libfast.so
g++ -O3 -march=native -mprefer-vector-width=512 -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -std=c++17 joint.cpp "$LIB" -Wl,-rpath,"$(dirname "$LIB")" -o libjoint.tmp.so && mv libjoint.tmp.so libjoint.so
g++ -DRT=double -O3 -march=native -mprefer-vector-width=512 -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -std=c++17 loc.cpp "$LIB" -Wl,-rpath,"$(dirname "$LIB")" -o libloc.so
g++ -DRT=double -O3 -march=native -mprefer-vector-width=512 -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -std=c++17 resp.cpp "$LIB" -Wl,-rpath,"$(dirname "$LIB")" -o libresp.so
