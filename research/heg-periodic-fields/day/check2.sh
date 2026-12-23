#!/bin/bash
set -euo pipefail
source day/env.sh
research_cpu day/validation.py refit64 refitP64 refit10 refit11 refitP10 refitP11
research_cpu day/validation.py stackS stackP stackS10 stackS11 stackP10 stackP11
