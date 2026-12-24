set -euo pipefail
source grid/env.sh
if research_cpu grid/mala.py 0 --fast; then
    echo "First short ramp now moved. Check acceptance before comparing."
else
    research_cpu -c 'from plane import data; d=data("gridFast10"); assert not d["valid"] and min(d["changes"])==0'
fi
