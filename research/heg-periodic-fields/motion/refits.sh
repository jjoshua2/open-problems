#!/usr/bin/env bash
# Source before target training. Held-out direct streams use R0 and R1.
source motion/env.sh
research_cpu motion/refit.py --cell 128 31
research_cpu motion/transfer_motion.py make
research_cpu motion/transfer_motion.py make --cell 128 31
research_cpu motion/refit.py
