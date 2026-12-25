set -euo pipefail
source grid/env.sh
export OMP_NUM_THREADS=1
research_cpu grid/oracle.py --out work/grid/audit-fixtures.json
