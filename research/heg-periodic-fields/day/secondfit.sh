#!/bin/bash
set -euo pipefail
source day/env.sh
measure confirm64 723000 64 --step .088 --leaps 7 --burn 700 --fit singlet64 --count 1792
measure stackS 723100 64 --fit stack64 --burn 640 --count 1360
measure stackP 723200 64 --fit stackP64 --spin polar --burn 640 --count 1360
measure stackSamp 723300 64 --fit stack64Amp --burn 640 --count 1360
measure stackPamp 723400 64 --fit stackP64Amp --spin polar --burn 640 --count 1360
measure stackS10 723500 128 --tw 0 --fit stack64 --burn 640 --count 1024
measure stackS11 723600 128 --tw 1 --fit stack64 --burn 640 --count 1024
measure stackP10 723700 128 --tw 0 --fit stackP64 --spin polar --burn 640 --count 1024
measure stackP11 723800 128 --tw 1 --fit stackP64 --spin polar --burn 640 --count 1024
research_cpu day/locked.py stackP10 stackP11
