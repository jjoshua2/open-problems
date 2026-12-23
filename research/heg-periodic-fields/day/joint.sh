#!/bin/bash
# Hold out a different bank for scalar vs nodal testing. Same basis across sizes.
set -euo pipefail
source day/env.sh
bash day/metric.sh
research_cpu day/scalar.py
research_cpu day/joint2.py train base64 stack64 4 .055 .80 .28 1
research_cpu day/joint2.py score transfer64 stack64Amp
research_cpu day/joint2.py score transfer64 stack64
research_cpu day/joint2.py score step10 stack64Amp
research_cpu day/joint2.py train ferro64 stackP64 4 .055 .80 .28 1
research_cpu day/joint2.py score ferro6411 stackP64Amp
research_cpu day/joint2.py score ferro6411 stackP64
research_cpu day/joint2.py score safe11 stackP64Amp
