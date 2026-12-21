#!/usr/bin/env bash
set -eu
g++ -std=c++17 -march=native -fPIC -shared -fopenmp -O3 -fno-math-errno stiffness/field.cpp -o stiffness/fields_native.so
g++ -std=c++17 -march=native -fPIC -shared -fopenmp -O3 -fno-math-errno stiffness/conjugate.cpp -o stiffness/conjugate.so
g++ -std=c++17 -march=native -fPIC -shared -fopenmp -O3 -fno-math-errno stiffness/bands.cpp -o stiffness/bands_native.so
g++ -std=c++17 -march=native -fPIC -shared -fopenmp -O3 -fno-math-errno stiffness/tangent.cpp -o stiffness/tangent_native.so
