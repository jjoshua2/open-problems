set -euo pipefail
source grid/env.sh
research_cpu grid/mixture.py gridG128r30{T,U}1{0,1} gridFrozen1{0,1}
