set -euo pipefail
source grid/env.sh
research_cpu grid/confirm.py V --extra
research_cpu grid/confirm.py TUV --report --extra
