set -euo pipefail
source grid/env.sh
research_cpu grid/campaign.py A --n 64 --r 30
