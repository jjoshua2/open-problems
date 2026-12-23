#!/bin/bash
# bash pub.sh CELL : checks, then pushes the packaged state to the research branch and writes the entry files against that commit
set -e; cd /home/claude/refit; export OMP_NUM_THREADS=${T:-2}; [ -n "$SKIP" ] || python3 entry.py $1 check > /tmp/check_$1.log 2>&1 || { tail -5 /tmp/check_$1.log; exit 1; }
B=/home/claude/br/research/heg2d-ladder/claude-refits; ls *.py *.sh *.cpp *.inc | grep -vxE '(fit4|t9|verifier_pieces)\.py' | xargs -I{} cp {} $B/; mkdir -p $B/results/$1; cp /mnt/project-files/heg2d-refits/$1/*.log $B/results/$1/; cp /mnt/project-files/heg2d-refits/$1/final.npz $B/results/$1/coefficients.npz
cd /home/claude/br; git add -A research; git -c user.name=Claude -c user.email=noreply@anthropic.com commit -qm "Refitted state of $1" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"; git push -q origin claude-heg2d-refits-20261223; H=$(git rev-parse HEAD); cd /home/claude/refit; python3 entry.py $1 write $H; echo $H
