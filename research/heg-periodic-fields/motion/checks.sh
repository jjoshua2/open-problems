#!/usr/bin/env bash
# In the research root with Cross complete and the day/guide31 kernels built.
source motion/env.sh
research_cpu motion/bridge.py --test
research_cpu motion/star.py --selftest
research_cpu motion/bridge.py mxG128r31X010 mxG128r31X110 8419000 --per 32 --out bridgeSameG
research_cpu motion/bridge.py mxC128r31X010 mxC128r31X110 8419010 --per 32 --out bridgeSameC
(
    export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
    research_cpu motion/oracle_motion.py mxG128r31X010 mxG128r31X011
    research_cpu motion/oracle_motion.py mxC128r31X010 mxC128r31X011 --bounded
)
research_cpu motion/readout.py 128 31 X0 X1 X2 X3 X4 X5 --recompute
