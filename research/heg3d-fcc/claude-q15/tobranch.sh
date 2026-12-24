#!/bin/bash
# copy code, optimized parameters and logs to the code branch, commit and push
T=/home/claude/q15b/research/heg3d-fcc/claude-q15; cd /home/claude/q15; mkdir -p $T/runs $T/pkg $T/verifier
mkdir -p $T/entries; cp -r entries/. $T/entries/ 2>/dev/null; cp pkg/state.py $T/pkg/; cp build.sh export.py heg.py opt.py pack.py samp.py sjb.cpp vscore.py lib.sh q*.sh v*.sh weights.sh fast.inc gen.py gen2.py gen3.py sjb_q14.cpp heg_q14.py crowd.py entry.py mkentry.py summ.py tune.py mkpicks.py picks.json bars.json t_all.py t_jax.py t_hf.py t_fast.py README.md CHECK.md ktail.py batch.py finish_template.py chk137.py chk178.py mkclaim.py combine.py mklog.py $T/ 2>/dev/null; cp pkg/state.py $T/pkg/
cp runs/s_*.log runs/h*.log runs/c_*.log runs/transfer_only.log $T/runs/ 2>/dev/null; cp runs/v_*.json runs/v_*.log $T/verifier/ 2>/dev/null; rm -f $T/verifier/*.ck.npz
cd $T && git add -A . && git commit -qm "$1

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>" && git push -q origin HEAD:claude-q15-fcc-20261223 2>&1 | tail -1; git log --oneline -1
