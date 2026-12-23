#!/bin/bash
set -euo pipefail
source day/env.sh
research_cpu day/diagnose.py twinP11 againP11 langevinP11 auditP11
research_cpu day/diagnose.py pool flux11 twinP11 againP11 langevinP11 auditP11
research_cpu day/diagnose.py twinP10 againP10 auditP10
research_cpu day/diagnose.py pool flux10 twinP10 againP10 auditP10
