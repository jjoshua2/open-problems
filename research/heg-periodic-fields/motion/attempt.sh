#!/usr/bin/env bash
source motion/env.sh
for phase in G C; do
    stem="mx${phase}"
    research_cpu motion/flex.py "${stem}flex" "${stem}128r31X"{0,1,2}1{0,1} \
        --stride 36 --amp-tag "${stem}amp" --half-tag "${stem}half"
done
