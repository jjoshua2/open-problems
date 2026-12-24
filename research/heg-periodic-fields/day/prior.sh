#!/bin/bash
set -euo pipefail
source day/env.sh
for j in 1 0; do
    research_cpu day/gasrestart.py "$j" --prior
done
research_cpu day/gascheck.py prior10 prior11
