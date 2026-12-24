#!/bin/bash
set -euo pipefail
source day/env.sh
research_cpu day/matchflux.py --reuse
research_cpu day/kinblocks.py
research_cpu day/compress.py
