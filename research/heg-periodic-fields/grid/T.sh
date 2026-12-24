set -euo pipefail
source grid/env.sh
research_cpu grid/campaign.py T --n 128 64 --r 30 33 31 32
