#!/bin/bash
set -euo pipefail
source day/env.sh
research_cpu day/orders.py verifyS10 verifyS11
research_cpu day/axisdrop.py nextS testS10 testS11 gasSB64 gasSB10 gasSB11 domainQ64 domainQ10 domainQ11
research_cpu day/smoothcheck.py
