#!/bin/bash
# Run only in the research root in a disposable clean export. See replay.md.
source flex24/env.sh
case "${1:-}" in
    build)
        # Keep X, day/data, and the fitted parent metadata. The X cards identify
        # disjoint historical streams for fresh.py, even in an A-only replay.
        test ! -e work/saved-flex24
        mv flex24/data work/saved-flex24
        mkdir flex24/data work/saved-motion
        shopt -s nullglob
        old=(motion/data/{tailpair_*,tail_summary.*,freshA3A8.*})
        if ((${#old[@]})); then mv "${old[@]}" work/saved-motion/; fi
        heg_cpu bash grid/replay.sh build
        heg_cpu bash grid/replay.sh initial ;;
    small)
        run_heg motion/panel.py A0 A1 --cell 128 31 --model 'mx{p}flex' --count 2048
        run_heg motion/panel.py A2 --cell 128 31 --model 'mx{p}flex' --count 2048
        for label in refit64 refit128 flex128; do run_heg motion/tailpair.py "$label" --smoke; done
        bash flex24/replay.sh controls ;;
    forward)
        run_heg flex24/forward.py
        for op in smoke run pool; do run_heg flex24/overlap.py "$op"; done ;;
    rpaths)
        run_heg motion/panel.py R0 R1
        run_heg motion/panel.py R2 --cell 64 30 ;;
    carry)
        for op in freeze score pool; do run_heg flex24/carry.py "$op"; done ;;
    wide)
        heg_cpu g++ -Wall -Wextra -std=c++17 -O3 -march=native -fopenmp -fPIC -shared flex24/wide.cpp -o work/flex24/wide.so
        for op in controls G C score; do run_heg flex24/wide.py "$op"; done
        run_heg flex24/widerun.py controls
        run_heg flex24/widerun.py smoke 0 1 2 ;;
    widegrid)
        run_heg grid/order.py --selftest
        for op in freeze score pool; do run_heg flex24/widecarry.py "$op"; done ;;
    first|second|first32|second32)
        program=flex24/widerun.py
        if [[ "$1" == *32 ]]; then program=flex24/at32.py; fi
        if [[ "$1" == first* ]]; then
            if [[ "$1" == first32 ]]; then run_heg "$program" smoke 0 1 2; fi
            run_heg "$program" run 0 1 2
            run_heg "$program" pool 0 1 2
        else
            run_heg "$program" run 3 4 5
            run_heg "$program" pool 3 4 5
            run_heg "$program" pool 0 1 2 3 4 5
        fi ;;
    *) echo 'See flex24/replay.md for the order of stages.' >&2; exit 1 ;;
esac
