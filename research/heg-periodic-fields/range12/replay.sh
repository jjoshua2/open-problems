#!/bin/bash
# Run from research/heg-periodic-fields, only in a disposable export.
source flex24/env.sh
stage="${1:-}"
BASE=work/range12/reference
mkdir -p work/range12 range12/data
case "$stage" in
    verify)
        run_heg range12/ledger.py 0
        run_heg range12/ledger.py 0 1
        run_heg range12/verify12.py ;;
    fresh)
        # Keep all frozen parameters and summaries. Requires a new rep >=2.
        [[ "${2:-}" =~ ^([2-9]|[1-9][0-9])$ ]]
        bash range12/run.sh direct "$2"
        bash range12/run.sh audit "$2"
        bash range12/run.sh test 32 "$2" ;;
    restart)
        # Refuse an in-place restart inside a git checkout or an active scratch tree.
        if git rev-parse --is-inside-work-tree >/dev/null 2>&1 || [[ -e "$BASE" ]] ||
                compgen -G 'work/flex24/*.npz' >/dev/null; then
            echo "Use a new git archive export." >&2
            exit 2
        fi
        mkdir -p "$BASE"/flex24
        mv range12/data "$BASE"/range12
        mkdir range12/data
        mv flex24/data/{newInner*.json,wide[GC][0-5]1[01].json,inner[GC].json,inner_wide*.json} "$BASE"/flex24/
        bash range12/run.sh build
        bash range12/run.sh kernel ;;
    parents)
        # Regenerate only the earlier 31-density trajectories used here.
        run_heg flex24/widerun.py run 0 1 2 3 4 5
        run_heg flex24/innerfit.py
        run_heg -c 'import sys; sys.path.pop(0); import innerscore as m; from itertools import product; a=m.Inner(); [m.score(a,p,31,i,t) for p,i,t in product("GC",(3,4,5),(0,1))]' ;;
    short)
        bash range12/run.sh fit
        for i in 0 1; do
            bash range12/run.sh direct "$i"
            bash range12/run.sh audit "$i"
        done
        bash range12/run.sh audit 0 1
        for n in 64 128; do run_heg range12/endpoints.py inner "$n" 0 1; done ;;
    paired)
        bash range12/run.sh test 31
        run_heg range12/ritz.py fit
        run_heg range12/ritz.py study 31
        run_heg range12/logmix.py fit
        run_heg range12/logmix.py study 31
        for i in 0 1; do bash range12/run.sh test 32 "$i"; done
        run_heg range12/contrast.py pool 32 0 1
        run_heg range12/ritz.py study 32 0
        run_heg range12/ritz.py study 32 0 1
        run_heg range12/logmix.py study 32 0 1
        run_heg range12/ledger.py --save 0
        run_heg range12/ledger.py --save 0 1
        run_heg range12/order12.py 0 1 ;;
    mixed)
        for n in 128 64; do
            run_heg range12/confirm12.py smoke mixed "$n" 0
            for i in 0 1; do
                run_heg range12/confirm12.py run mixed "$n" "$i"
                run_heg range12/confirm12.py pool mixed "$n" "$i"
            done
            run_heg range12/confirm12.py pool mixed "$n" 0 1
            run_heg range12/endpoints.py mixed "$n" 0 1
        done ;;
    select)
        run_heg range12/windowfit.py 72 54 63 84
        run_heg range12/windows.py 31 128 ;;
    transfer)
        for n in 128 64; do run_heg range12/windows.py 32 "$n" 0 1; done
        run_heg range12/verify12.py --save ;;
    target)
        [[ "${2:-}" == 64 || "${2:-}" == 128 ]]
        run_heg range12/target.py "$2"
        run_heg range12/target.py "$2" --run ;;
    *) echo 'See range12/replay.md for stages and prerequisites.' >&2; exit 2 ;;
esac
