#!/bin/bash
set -euo pipefail
source day/env.sh
research_cpu day/compare2.py stackSamp stackS 724000 896
research_cpu day/compare2.py stackPamp stackP 724010 896
research_cpu day/compare2.py confirm64 stackS 724020 896
research_cpu day/compare2.py refitP64 stackP 724030 896
for j in 0 1; do
    research_cpu day/compare2.py refit1$j stackS1$j $((724040+10*j)) 512
    research_cpu day/compare2.py refitP1$j stackP1$j $((724060+10*j)) 768
done
