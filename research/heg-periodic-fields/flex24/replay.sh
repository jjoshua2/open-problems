#!/bin/bash
# Precondition for 'controls', 'score', and 'other' is a clean grid build.
source flex24/env.sh
case "${1:-}" in
    fresh)
        run_heg motion/panel.py A3 A4 A5 A6 A7 A8 --cell 128 31 --model 'mx{p}flex' --count 8192
        for trial in refit64 refit128 flex128; do
            run_heg motion/tailpair.py "$trial"
        done ;;
    controls)
        heg_cpu g++ -Wall -Wextra -std=c++17 -O3 -march=native -fopenmp -fPIC -shared flex24/angular.cpp -o work/flex24/angular.so
        run_heg flex24/check.py
        run_heg flex24/nodal.py --test
        run_heg motion/fresh.py --smoke --out work/flex24
        run_heg motion/tail_summary.py --smoke
        run_heg flex24/nodal.py --smoke ;;
    audit)
        run_heg motion/fresh.py
        run_heg motion/tail_summary.py
        run_heg flex24/nodal.py ;;
    train)
        for p in G C; do run_heg flex24/train.py "$p"; done ;;
    score)
        for i in 5 6 7 8; do
            for p in G C; do run_heg flex24/score.py "$p" --stage "$i"; done
        done
        run_heg flex24/score.py pool ;;
    other)
        for name in refit64 flex128 refit128; do run_heg flex24/other.py "$name"; done ;;
    actual)
        run_heg flex24/actual.py
        run_heg flex24/full.py smoke 0 1 ;;
    full)
        run_heg flex24/full.py run 0 1
        run_heg flex24/full.py pool 0 1 ;;
    repeat)
        run_heg flex24/full.py run 2 3
        run_heg flex24/full.py pool 2 3
        run_heg flex24/full.py pool 0 1 2 3 ;;
    *) echo 'Choose fresh, controls, audit, train, score, other, actual, full or repeat' >&2; exit 1 ;;
esac
