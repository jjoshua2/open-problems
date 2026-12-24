#!/bin/bash
set -euo pipefail
source day/env.sh
research_cpu day/ceiling.py
for j in 0 1; do
    research_cpu day/gasrestart.py "$j" --cap
    research_cpu day/gascheck.py "capped1$j"
done
research_cpu day/captest.py
