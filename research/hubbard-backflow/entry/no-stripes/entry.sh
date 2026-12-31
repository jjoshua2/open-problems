#!/bin/bash
# entry.sh U : build the entry branch from upstream main, validate, push (replaces only our own unpublished branch of the same name)
set -e; U=$1; C=$(git -C /home/user/hb rev-parse claude/project-thread-mm040m); B=submit-hubbard-12x12-120-u$U-no-stripes-20261230; W=/home/user/ns$U; T=/mnt/project-files/hubbard-order/entries-no-stripes
cd /home/user/hb; git fetch -q https://github.com/quantum-many-body-leaderboard/open-problems main; [ -d $W ] || git worktree add -q -b $B $W FETCH_HEAD; cd $W
grep -q '"Claude Opus 5.6"' agents.json || sed -i 's/^    "Claude Opus 5.5": \[\],/    "Claude Opus 5.6": [],\n&/' agents.json
O=submissions/Hubbard/square_144_P_60_$U/2026-12-30_jjoshua2_no-stripes-two-body-response
python3 $T/mkns.py $U $C $O $T/$B.md; git add -A; git commit -qm "Hubbard/square_144_P_60_$U: conditioned backflow without stripes, two-body response

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_017G5PMTxqfDNjA6AePQkAKV"
QMBL_DIR=/tmp/qmbl node scripts/validate.mjs 2>&1 | tail -5; git show --stat HEAD | tail -6; git push -q origin $B; git rev-parse HEAD
