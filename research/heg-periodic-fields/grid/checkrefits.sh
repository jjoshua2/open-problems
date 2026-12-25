set -euo pipefail
source grid/env.sh
export OMP_NUM_THREADS=1
research_cpu grid/oracle.py --check64 gridG64r30T10 gridG64r30T11 --out grid/data/refit64.json
research_cpu grid/verify_refits.py work/day
