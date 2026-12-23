#!/bin/bash
set -euo pipefail
source day/env.sh
research_cpu day/rescue.py
measure safe11 721700 128 --tw 1 --spin polar --count 1216
research_cpu day/fit2.py score aligned64 safe11
research_cpu day/fit2.py train safe11 aligned11 .055 .35 .9 1.3 128
measure ferro6411 721600 64 --tw 1 --spin polar --count 1216
research_cpu day/locked.py ferro6411 ferro10 safe11
