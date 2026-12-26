#!/bin/bash
set -euo pipefail
source grid/env.sh
mkdir -p work/guide31 guide31/data
date -u
research_cpu guide31/crystal.py "$1"
date -u
