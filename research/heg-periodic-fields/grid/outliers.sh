set -euo pipefail
source grid/env.sh
research_cpu - <<'PY'
from bounded import remeasure
from report import read
for n,r in [(64,30),(64,31),(128,31)]:
    for k in "VWXYZ":
        for arm in read(f"direct{n}r{r}{k}")["arms"][2:]:
            if arm["wTail"][-1]>500 or arm["ESS"]<.10:
                remeasure(arm["keys"][0])
PY
