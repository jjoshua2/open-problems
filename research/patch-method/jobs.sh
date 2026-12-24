#!/bin/bash
# every patch of the test, four at a time; big ones first within each group
export OMP_NUM_THREADS=1
{ for m in "j1j2 0" "j1j2 0.2" "j1j2 0.5" "ss 0.7"; do
    echo "$m 2 2 50"; echo "$m 4 2 50"; echo "$m 4 4 200"; echo "$m 6 4 300"; done
  for m in "j1j2 0" "j1j2 0.2" "j1j2 0.5" "ss 0.7"; do echo "$m 6 6 500"; done
  for m in "j1j2 0" "j1j2 0.2" "j1j2 0.5" "ss 0.7"; do echo "$m 8 6 700"; done
  for m in "j1j2 0" "j1j2 0.2" "j1j2 0.5" "ss 0.7"; do echo "$m 8 8 1200"; done
} | xargs -P 4 -L 1 sh -c 'python3 patches.py "$@" > "logs/$1-$2-$3x$4-$5.log" 2>&1' _
