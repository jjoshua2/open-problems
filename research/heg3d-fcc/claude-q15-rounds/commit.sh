#!/bin/bash
# commit.sh "message": tools, weights and logs of the carried states on the code branch; prints the commit
T=/home/claude/q15b/research/heg3d-fcc/claude-q15-rounds; mkdir -p $T/states $T/logs; cd /home/claude/rounds; cp w/{fast,own2,settle,start136,mkr,starts_w,starts_long}.py w/{rq,pack,crowd,crowd6,crowd7,commit}.sh $T/; cp w/[fo][0-9]*_*.log w/o*_*.json w/c[rwl]*.log $T/logs/ 2>/dev/null
for d in out/*; do grep -q '"pass": true' $d/logpsi.log && { mkdir -p $T/states/$(basename $d); cp $d/params.npz $d/logpsi.log $T/states/$(basename $d)/; }; done
[ -f $T/README.md ] || cat > $T/README.md <<'R'
# The 136-electron rounds state carried to other fcc cells

Prepared by an AI system (Claude), not checked by a person. The state is `qmbl-gas-rounds-spin` of this fork (branch `claude/project-thread-36o0v6`, commit c964ac0d), used unchanged. `fast.py` writes our plain state of a cell (`../claude-q15`) in its numbers and adds what training changed at 136 electrons and the same density. `own2.py` measures it with that folder's own sampler and can go on after a stop. `states/` holds the numbers, `logs/` the output. Paths are those of our machine.
R
cd /home/claude/q15b && git add -A research/heg3d-fcc/claude-q15-rounds && { git diff --cached --quiet || git commit -qm "$1

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>"; }; git push -q origin HEAD:claude-q15-fcc-20261223; git log -1 --format=%H
