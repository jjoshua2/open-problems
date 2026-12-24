#!/bin/bash
set -euo pipefail
source day/env.sh
bash day/test30.sh 64 757000 5120 echo
bash day/test30.sh 128 758000 3072 echo
research_cpu day/frontier.py new64 new128 echo64 echo128
