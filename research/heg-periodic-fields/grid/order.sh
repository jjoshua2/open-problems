set -euo pipefail
source grid/env.sh
research_cpu grid/order.py --selftest
research_cpu grid/observables.py
