#!/bin/bash
# Input batch numbers, e.g. 3 4. Use a clean worktree to repeat the whole job.
set -euo pipefail
source grid/env.sh
mkdir -p guide31/data
research_cpu guide31/control.py
research_cpu guide31/report31.py analyze "$@"
research_cpu guide31/transfer.py models
research_cpu guide31/transfer.py fresh "$@"
research_cpu guide31/transfer.py past
