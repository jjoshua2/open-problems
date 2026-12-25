set -euo pipefail
source grid/env.sh
research_cpu grid/confirm.py WXYZ
research_cpu grid/confirm.py VWXYZ --report
research_cpu grid/confirm.py TUVWXYZ --report
