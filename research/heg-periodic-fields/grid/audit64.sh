#!/bin/bash
set -euo pipefail
source grid/env.sh
export OMP_NUM_THREADS=1
research_cpu grid/oracle.py --check64 gridG64r30A10 gridG64r30A11
research_cpu grid/oracle.py
