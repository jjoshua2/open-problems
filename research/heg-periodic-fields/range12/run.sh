#!/bin/bash
# Source or run from research/heg-periodic-fields. Use disposable output directories.
source flex24/env.sh
mkdir -p range12/data work/range12
case "${1:-}" in
    build)
        heg_cpu bash grid/replay.sh build
        heg_cpu bash grid/replay.sh initial
        for f in angular wide; do
            heg_cpu g++ -O3 -march=native -fopenmp -std=c++17 -fPIC -shared "flex24/$f.cpp" -o "work/flex24/$f.so"
        done ;;
    direct)
        for n in 64 128; do run_heg flex24/innerdirect.py --run --size "$n" --rep "$2"; done ;;
    kernel)
        heg_cpu g++ -Wall -Wextra -O3 -march=native -fopenmp -std=c++17 -fPIC -shared range12/two.cpp -o work/range12/two.so
        run_heg range12/coupled.py ;;
    fit) run_heg range12/fits.py ;;
    audit)
        shift
        run_heg range12/inspect12.py run "$@"
        run_heg range12/inspect12.py pool "$@"
        run_heg range12/mixture.py "$@" ;;
    test)
        shift
        run_heg range12/contrast.py score "$@"
        run_heg range12/contrast.py pool "$@" ;;
    *) echo 'Expected build, direct NREP, kernel, fit, audit REPS or test RS [REPS]' >&2; exit 2 ;;
esac
