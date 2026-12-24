#!/bin/bash
set -euo pipefail
source grid/env.sh
case "${1:-}" in
    build)
        bash day/replay.sh build
        research_cpu day/scalar.py
        research_cpu day/gasbuild.py
        research_cpu day/ceiling.py
        bash day/metric.sh
        cp day/data/gramCheck.json grid/data/gramCheck.json ;;
    *) bash "grid/$1.sh" ;;
esac
