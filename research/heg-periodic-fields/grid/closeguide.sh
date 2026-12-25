set -euo pipefail
source grid/env.sh
research_cpu - <<'PY'
from umbrella import run
for n,r in [(128,31),(64,31),(64,30)]:
    for t in (0,1):
        run(n,r,t,rep=1,count=6144)
PY
research_cpu grid/guide_result.py
