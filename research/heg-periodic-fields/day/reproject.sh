#!/bin/bash
set -euo pipefail
source day/env.sh
research_cpu day/cosets.py domainL64 domainQ64 domainL10 domainL11 domainQ10 domainQ11
