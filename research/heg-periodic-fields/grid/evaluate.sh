set -euo pipefail
source grid/env.sh
bash grid/closeguide.sh
if ! test -e grid/data/fixtures.json; then
    OMP_NUM_THREADS=1 research_cpu grid/fixtures.py
fi
bash grid/checkfixtures.sh
bash grid/quality.sh
research_cpu grid/controls.py TU
