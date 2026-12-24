#!/bin/bash
# Run from research/heg-periodic-fields. Stages are sequential for a clean replay.
set -euo pipefail
source day/env.sh
case "${1:-help}" in
  build)
    research_cpu release/build.py
    bash follow/build.sh
    g++ -O3 -march=native -fopenmp -std=c++17 -shared -fPIC spinsector/angle.cpp -o work/day/angle.so
    research_cpu day/compile2.py
    g++ -std=c++17 -O3 -march=native -fopenmp -shared -fPIC day/fourier.cpp -o work/day/density.so
    ;;
  oracle)
    export OMP_NUM_THREADS=1
    research_cpu day/chain3.py adapt 710000 1250 384 12
    research_cpu day/report3.py fit
    research_cpu day/chain3.py hold 711000 2400 2048 12
    research_cpu day/report3.py hold
    research_cpu day/chain3.py repeat 712000 2400 2048 12
    research_cpu day/report3.py repeat
    research_cpu day/report3.py hold repeat
    ;;
  banks)
    # Earlier coordinates are needed only for the audits and pilot.
    [[ -e work/longRefine.npz ]] || research_cpu -c 'from common import BCC,put;from evaluate import run; a=run(BCC("refine"),"longRefine",559000,3000,1152,6,.136);a.update(fit="refine",short=False);put("longRefine",a)'
    [[ -e work/T32.npz ]] || research_cpu release/run.py T32 pure --n 64 --rs 32 --params x64_32_10 --burn 600 --count 192 --seed 325032 --partial
    [[ -e work/Trepeat.npz ]] || research_cpu release/run.py Trepeat pure --n 64 --rs 32 --params x64_32_10 --burn 1600 --count 416 --seed 330200 --partial
    for tw in 0 1; do
      [[ -e work/L1$tw.npz ]] || research_cpu release/run.py L1$tw pure --n 128 --tw $tw --params x128_32_1$tw --burn 420 --count 96 --seed 32400$tw
      [[ -e work/hung1$tw.npz ]] || research_cpu follow/hungarian.py "$tw"
    done
    [[ -e work/extended224_11.npz ]] || research_cpu follow/hungarian.py 1 224 1
    ;;
  audits)
    research_cpu -c 'from oracle import unittest; unittest()'
    research_cpu day/test_plane.py
    research_cpu day/dcheck.py
    research_cpu day/fit2.py train T32 pilot
    research_cpu day/fit2.py score pilot Trepeat hung10 hung11 extended224_11
    research_cpu day/audit2.py
    measure tiny64 720100 64 --fit pilot --chains 4 --burn 12 --count 16 --original
    measure tiny128 720200 128 --tw 1 --fit pilot --chains 4 --burn 12 --count 16 --original
    ;;
  solids|fluids) bash day/sweep.sh "$1" ;;
  matchflux) research_cpu day/matchflux.py ;;
  survey) research_cpu day/survey.py ;;
  final32) research_cpu day/final32.py ;;
  crossing) research_cpu day/crossing.py ;;
  results) research_cpu day/results.py ;;
  refine64) bash day/refine30.sh 64 ;;
  refine128) bash day/refine30.sh 128 ;;
  prior|recover|echo|fourth|rematch|axisrun|physics|quarter|diagnostics|gasrepeat|gasfull|late|balance|direct|fresh|recheck|replacement|joint|secondfit|bridges|check2|metric|mobility|fluidspin|wide|reproject|order|confirm|flux|kinetic|liquids|replicate|nextfit|third|walls|sound|twins|long2) bash "day/$1.sh" ;;
  *) echo 'See day/README.md for the order of replay stages.'; exit 2 ;;
esac
