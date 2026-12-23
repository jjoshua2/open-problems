#!/bin/bash
set -euo pipefail
source day/env.sh
# Same bounded drift and state as the prior MALA, 2600 discarded steps and
# fresh labels every fifth step. Evaluate the kinetic kernel by full quadrature.
measure mala11 720800 128 --tw 1 --mala --burn 2600 --step .18 --leaps 5 --count 1152
measure mala10 720900 128 --tw 0 --mala --burn 2600 --step .18 --leaps 5 --count 1152
research_cpu day/combine.py
