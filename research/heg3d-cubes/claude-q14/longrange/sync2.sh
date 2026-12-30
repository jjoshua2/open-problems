#!/bin/bash
D=/mnt/project-files/heg3d-cubes-q14/longrange; mkdir -p $D/runs; while true; do cp -u /home/claude/q14c/*.{py,cpp,inc,sh} $D/; cp -ru /home/claude/q14c/pkg $D/; for f in /home/claude/q14c/runs/*; do case $f in *.tmp*) ;; *) cp -u "$f" $D/runs/;; esac; done; sleep 240; done
