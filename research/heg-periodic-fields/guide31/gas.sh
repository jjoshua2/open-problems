#!/bin/bash
set -euo pipefail
source grid/env.sh
mkdir -p work/guide31 guide31/data
for t in 0 1; do
    date -u
    research_cpu - "$1" "$t" <<'PY'
import sys
from umbrella import run
rep,t=map(int,sys.argv[1:])
assert rep in (3,4,5)
run(128,31,t,rep=rep,count=8192)
PY
done
