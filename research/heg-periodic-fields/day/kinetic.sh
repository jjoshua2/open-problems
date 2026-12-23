#!/bin/bash
# Prespecified extension after two positive polarized 11 balance residuals.
set -euo pipefail
source day/env.sh
measure langevinP11 732000 128 --spin polar --tw 1 --fit twinP --mala --step .156 --burn 4800 --leaps 7 --count 3584
measure auditP11 732100 128 --spin polar --tw 1 --fit twinP --step .098 --leaps 9 --burn 1900 --count 4096
measure auditP10 732200 128 --spin polar --tw 0 --fit twinP --step .098 --leaps 9 --burn 1900 --count 4096
research_cpu day/locked.py langevinP11 auditP10 auditP11
research_cpu day/extension.py
