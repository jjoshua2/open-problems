#!/bin/bash
set -euo pipefail
source day/env.sh
g++ -std=c++17 -O3 -march=native -fopenmp -shared -fPIC day/elastic.cpp -o work/day/elastic.so
research_cpu day/elastic.py
research_cpu day/acoustic.py train shearS refit64
research_cpu day/acoustic.py train shearP refitP64
for ext in density transverse isotropic full; do
   research_cpu day/acoustic.py score shearS$ext confirm64 refit10 refit11
   if [[ $ext != isotropic ]]; then
      research_cpu day/acoustic.py score shearP$ext refitP6411 refitP10 refitP11
   fi
done
