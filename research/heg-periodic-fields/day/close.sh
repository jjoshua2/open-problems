#!/bin/bash
set -euo pipefail
source day/env.sh
research_cpu day/report30.py
research_cpu day/movement.py
research_cpu day/bankcheck.py
research_cpu day/traps.py
research_cpu day/frontier.py new64 new128 echo64 echo128
