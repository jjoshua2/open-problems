#!/bin/bash
set -euo pipefail
source day/env.sh
for j in 0 1; do
    research_cpu day/gasrestart.py "$j"
done
research_cpu day/gascheck.py recover10 recover11
